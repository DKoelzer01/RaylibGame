// world/s0-look (#5655): a capture only, two views of the S0 test spot held for 10 s of sim each. The switches come from
// the environment (RAYLIBGAME_WATER_S0, RAYLIBGAME_FALLS_DRAW), so one file gives the ON and the OFF recording. Recording
// starts (--record-on-cue) once S0's water has run long enough for the fall to pour; with the switch off, after as long,
// and only when no terrain chunk is pending. Day, fixed: the start is at the spot (--day puts the sun over it) and the
// planet does not turn (--time-scale 0). Clear sky comes from RAYLIBGAME_WEATHER_FORCE=0 in the run's environment.
#include "scenario.h"
#include "s0spot.h"
#include "s0terrain.h"
#include "voxel.h"
#include "bodies.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cstdlib>
#include <string>

namespace {
// Terrain still to be built or drawn: wanted nodes with no mesh, gaps on screen, and the build and upload queues.
struct Pending {
    int nodes = 0, uncovered = 0, queued = 0, running = 0, uploads = 0, drawn = 0;
    bool none() const { return nodes + uncovered + queued + running + uploads == 0; }
    std::string text() const {
        return "chunks pending: " + std::to_string(nodes) + " unbuilt, " + std::to_string(uncovered) + " uncovered, " +
               std::to_string(queued) + " queued, " + std::to_string(running) + " running, " + std::to_string(uploads) +
               " uploads; drawn " + std::to_string(drawn);
    }
};
Pending PendingTerrain(const Planetoid& p) {
    const WorldStats& w = GetWorldStats();
    Pending n;
    for (const auto& kv : p.nodes) if (!kv.second->ready && !kv.second->background) ++n.nodes;
    n.uncovered = w.lodUncovered; n.queued = w.queuedJobs; n.running = w.runningJobs;
    n.uploads = w.pendingUploads; n.drawn = w.chunks;
    return n;
}
}

SCENARIO("world/s0-look") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day", "--time-scale", "0", "--spawn-dir", "-0.0217068", "0.3338621", "0.9423720" };
    s.timeout = 900.0;
    s.record = false;
    s.needsRender = true;
    s.step("the water runs", 600.0, [](ScenarioCtx& c) {
        const char* e = getenv("RAYLIBGAME_WATER_S0");
        c.waitingForWall("S0 water running");
        if (!e || std::string(e) != "1") return c.t >= 40.0;
        const s0spot::Spot* spot = s0spot::Active();
        return spot && spot->snapshot().tick >= 1600; // 40 s: c17's strands appear from about tick 1200
    });
    struct View { const char* name; float ex, ey, ealt, tx, ty, talt; };
    // world/s0-spot's first two views. Box coordinates (m east, m north, m above sea level).
    static const View views[] = {
        { "fall_from_lake", -26.0f, -4.0f, 627.0f, 16.0f, 0.0f, 628.0f },
        { "from_bank", -4.0f, 24.0f, 629.0f, 12.0f, 0.0f, 626.0f },
    };
    for (const View& v : views) {
        s.step(std::string(v.name) + " settle", 600.0, [&v](ScenarioCtx& c) {
            const float R = c.field->radius;
            auto at = [R](float x, float y, float alt) { return Vector3Scale(s0terrain::DirAt(x, y, R), R + alt); };
            if (c.t < 0.5) { // the eye at least 2 m over the ground, so the camera is never inside the terrain
                const float ground = c.field->elevation(s0terrain::DirAt(v.ex, v.ey, R));
                const float eye = std::max(v.ealt, ground + 2.0f);
                static const View* noted = nullptr;
                if (noted != &v) c.note(std::string(v.name) + ": eye " + std::to_string(eye) + " m, ground " + std::to_string(ground) + " m");
                noted = &v;
                c.camera(at(v.ex, v.ey, eye), at(v.tx, v.ty, v.talt), s0terrain::DirAt(v.ex, v.ey, R));
            }
            c.waitingForWall("no terrain chunk pending");
            if (c.t < 3.0) return false;
            return PendingTerrain(*c.body).none() || c.wall >= 240.0; // past 240 s: record anyway, the check below fails
        });
        s.step(v.name, 100.0, [&v](ScenarioCtx& c) {
            static const View* started = nullptr;
            if (started != &v) { // this frame is the step's first recorded one
                started = &v;
                const Pending n = PendingTerrain(*c.body);
                c.note(std::string(v.name) + " first frame, " + n.text());
                c.check(std::string(v.name) + ": no chunk pending at the first frame", n.none(), n.text());
            }
            c.cue();
            if (c.t < 10.0) return false;
            c.note(std::string(v.name) + " last frame, " + PendingTerrain(*c.body).text());
            const char* e = getenv("RAYLIBGAME_WATER_S0");
            const bool on = e && std::string(e) == "1";
            c.check(std::string(v.name) + ": the S0 spot exists exactly when switched on", (s0spot::Active() != nullptr) == on);
            return true;
        });
    }
}
