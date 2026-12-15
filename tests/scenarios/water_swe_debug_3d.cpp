// water/swe-debug-e..h (#4339 slice 2, #4176 scenes E-H): the S0 seam scenes (swe_scenes.h: a 2D grid and a 3D box joined
// by Coupled) run in the game and drawn by the debug view (swedbg.h, RAYLIBGAME_SWE_DEBUG=1): the 2D surface with the
// water material over its bed, the box's water cells (blue: supported, pale: falling, whiter: faster), its rock as wires,
// and the seam overlay (a face per port: green in, orange out, grey wires idle). Each scene runs its unit test's sim length
// (E 240 s, F 960 s, G 400 s, H 300 s) over 300 rendered frames. The scenario owns the scene and steps it; swedbg only
// reads. Gates (exact mass and seam ledgers at every tick) and the scene's own outcome are reported; the 1 cm seam-step
// gates are the unit tests' (SweScenes.*).
#include "scenario.h"
#include "player.h"
#include "world.h"
#include "swe3d.h"
#include "swe_scenes.h"
#include "swedbg.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>

namespace {
constexpr int kFrames = 300; // rendered frames over the scene's run (recorded every 3rd: 100 frames)
struct State {
    Vector3 feet{}, up{ 0, 1, 0 };
    Matrix place{};
    std::unique_ptr<swe::SceneRig> sc;
    int tick = 0, ticks = 0, perFrame = 1;
    int64_t worstLedger = 0, worstSeam = 0;
    int seamActiveFrames = 0, maxFalling = 0, maxWet = 0;
    double maxFallMs = 0;
} S;

int FallingCells(const swe::Cells& c, double* fastest) {
    int n = 0;
    for (int k = 0; k < c.nz(); ++k)
        for (int j = 0; j < c.ny(); ++j)
            for (int i = 0; i < c.nx(); ++i)
                if (!c.solid(i, j, k) && c.fillUm(i, j, k) > 0 && !c.supported(i, j, k)) {
                    ++n;
                    *fastest = std::max(*fastest, -c.velE9(i, j, k, 2) * 1e-9);
                }
    return n;
}

void Define(ScenarioDef& s, char id) {
    s.tags = { "water", "visual" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day", "--no-hud", "--record-on-cue", "--record-every", "3", "--frames", "100" };
    s.timeout = 240.0;
    s.needsRender = true;
    s.env = { { "RAYLIBGAME_SWE_DEBUG", "1" } };
    s.step("place the S0 scene", 30.0, [id](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        S.sc = swe::MakeScene(id);
        if (!S.sc) { c.fail("no such scene"); return true; }
        S.feet = c.body->toLocalD(player.position).toFloat();
        S.up = Vector3Normalize(S.feet);
        S.ticks = (int)std::lround(S.sc->seconds * 40);
        S.perFrame = (S.ticks + kFrames - 1) / kFrames;
        swedbg::Load(&S.sc->g);
        swedbg::Load3D(&S.sc->c, S.sc->ox, S.sc->oy);
        swedbg::SetSeamOverlay(true);
        swedbg::Place(Vector3Add(S.feet, Vector3Scale(S.up, 3.0f)), S.up, &S.place); // 3 m over the ground at the feet
        swedbg::Step(0);
        c.note(TextFormat("scene %s: 2D %d x %d, box %d x %d x %d at (%d, %d), %d ports; %.0f s sim in %d ticks of 25 ms, "
                          "%d per frame", S.sc->name.c_str(), S.sc->g.nx(), S.sc->g.ny(), S.sc->c.nx(), S.sc->c.ny(),
                          S.sc->c.nz(), S.sc->ox, S.sc->oy, S.sc->c.portCount(), S.sc->seconds, S.ticks, S.perFrame));
        c.cue();
        return true;
    });
    s.step("run the scene", 120.0, [id](ScenarioCtx& c) {
        swe::SceneRig& sc = *S.sc;
        // camera: from the south-east and above, at the box's middle (grid-local x, y across, z up)
        const float dx = sc.g.config().cellMm * 1e-3f;
        const float bw = sc.c.nx() * dx, bh = sc.c.ny() * dx, top = sc.c.floorUm(sc.c.nz()) * 1e-6f;
        const float D = std::max(14.0f, std::max({ bw, bh, top - sc.c.floorUm(0) * 1e-6f }) * 1.9f + 8.0f);
        const Vector3 mid{ sc.ox * dx + bw * 0.5f, sc.oy * dx + bh * 0.5f, top * 0.4f };
        const Vector3 eye{ mid.x + 0.6f * D, mid.y - 0.8f * D, mid.z + 0.55f * D };
        c.camera(Vector3Transform(eye, S.place), Vector3Transform(mid, S.place), S.up);
        c.waitingFor("the scene's sim time");
        for (int q = 0; q < S.perFrame && S.tick < S.ticks; ++q, ++S.tick) {
            swe::SceneEvents(sc, id, S.tick);
            sc.s.step(25000);
            S.worstLedger = std::max<int64_t>(S.worstLedger, std::llabs(sc.g.massErrorUm()) + std::llabs(sc.c.massErrorUm()));
            S.worstSeam = std::max<int64_t>(S.worstSeam, std::llabs(sc.s.seamErrorUm()));
        }
        swedbg::Step(25000);
        const swedbg::CellView& v = swedbg::View();
        if (v.portsIn + v.portsOut > 0) ++S.seamActiveFrames;
        S.maxWet = std::max(S.maxWet, v.wetCells);
        S.maxFalling = std::max(S.maxFalling, FallingCells(sc.c, &S.maxFallMs));
        return S.tick >= S.ticks;
    });
    s.step("report", 10.0, [id](ScenarioCtx& c) {
        swe::SceneRig& sc = *S.sc;
        const swe::Cells& b = sc.c;
        int wet3 = 0;
        for (int k = 0; k < b.nz(); ++k)
            for (int j = 0; j < b.ny(); ++j)
                for (int i = 0; i < b.nx(); ++i) if (!b.solid(i, j, k) && b.fillUm(i, j, k) > 0) ++wet3;
        c.note(TextFormat("%s after %.0f s: %d wet 3D cells (max %d), falling max %d at up to %.2f m/s, seam active in %d of "
                          "%d frames, worst ledger %lld um, worst seam %lld um", sc.name.c_str(), sc.g.timeUs() * 1e-6,
                          wet3, S.maxWet, S.maxFalling, S.maxFallMs, S.seamActiveFrames, kFrames,
                          (long long)S.worstLedger, (long long)S.worstSeam));
        c.check("RAYLIBGAME_SWE_DEBUG is on", swedbg::Active());
        c.eq("mass error, 2D + 3D, worst over every tick (um)", (double)S.worstLedger, 0.0);
        c.eq("seam ledger 2D seam + 3D ports, worst over every tick (um)", (double)S.worstSeam, 0.0);
        c.eq("the view's water boxes equal the box's wet cells", (double)swedbg::CellCount(), (double)wet3);
        c.eq("the view's seam faces equal the ports", (double)swedbg::View().seam.size(), (double)b.portCount());
        c.gt("frames with water crossing the seam", (double)S.seamActiveFrames, 0.0);
        if (id == 'E') {
            c.gt("falling (unsupported) cells in the waterfall", (double)S.maxFalling, 0.0);
            c.gt("the fall's fastest downward speed (m/s; sqrt(2 g 9 m) = 13.3)", S.maxFallMs, 8.0);
        } else if (id == 'F') {
            int64_t held = 0;
            for (int j = 1; j <= 6; ++j) for (int i = 1; i <= 8; ++i) for (int k = 0; k <= 1; ++k) held += std::min(b.fillUm(i, j, k), b.capUm());
            c.gt("the cave chamber's fill (fraction of its 96 m^3)", held * 1e-6 / 96.0, 0.95);
        } else if (id == 'G') {
            double out = 0; int n = 0;
            for (int j = 0; j < 30; ++j) for (int i = 0; i < 40; ++i)
                if (!(i >= 15 && i < 25 && j >= 10 && j < 20)) { out += sc.g.surfaceUm(i, j) * 1e-6; ++n; }
            out /= n;
            double up = -1;
            for (int k = b.nz() - 1; k >= 4 && up < 0; --k)
                if (!b.solid(3, 6, k) && b.fillUm(3, 6, k) > 0) up = (b.floorUm(k) + std::min(b.fillUm(3, 6, k), b.capUm())) * 1e-6;
            c.gt("the flood outside reaches the upper storey (m)", out, 4.2);
            c.near("upstairs (3, 6) settles at the outside level (m; snapshot, the basin seiches a few cm)", up, out, 0.08);
        } else if (id == 'H') {
            const double wl = sc.g.surfaceUm(5, 4) * 1e-6, el = sc.g.surfaceUm(34, 4) * 1e-6;
            c.near("the pools meet: west vs east level (m)", wl, el, 0.03);
        }
        return true;
    });
}
} // namespace

SCENARIO("water/swe-debug-e") { Define(s, 'E'); }
SCENARIO("water/swe-debug-f") { Define(s, 'F'); }
SCENARIO("water/swe-debug-g") { Define(s, 'G'); }
SCENARIO("water/swe-debug-h") { Define(s, 'H'); }
