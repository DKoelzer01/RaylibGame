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
#include "ipbf_solver.h"
#include "jobsystem.h"
#include "swe_scenes.h"
#include "swedbg.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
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
// water/swe-slosh-e, -f (#4176 pass c): the seam's slosh, close up. Fast-forwards the scene (no frames: whole seconds
// of sim per frame) to t0 (default 600 s, inside F's 560-960 s window; SWE_SLOSH_T0_S overrides), then records 12 s at
// 0.25 s of sim a frame (48 frames) from a side camera at the seam, the levels coloured by their deviation from a 30 s
// running mean (blue low, red high, saturated at 2 cm, the same for before and after; SWE_SLOSH_SCALE_MM overrides) and falling cells as sheets.
// Reports, over the last 40 s before t0 and the 12 s window, the time-rms of the levels on both sides of each seam
// (row ny/2) and the mean step across it. E is the control (its pool seam).
constexpr int kSloshFrames = 48, kSloshTicksPerFrame = 10; // 0.25 s a frame, 12 s
struct Slosh {
    double t0 = 600, scaleM = 0.02;
    int ffTicks = 0;
    int frame = 0, lastDraw = -1;
    // [seam 0 west, 1 east][0 the 2D column outside, 1 the box column inside]: sums of level and level^2, and step
    double sum[2][2] = {}, sq[2][2] = {}, step[2] = {};
    int n = 0;
} L;

void SampleSeams(const swe::SceneRig& sc) {
    const int j = sc.c.ny() / 2;
    const int out[2] = { sc.ox - 1, sc.ox + sc.c.nx() }, in[2] = { 0, sc.c.nx() - 1 };
    for (int e = 0; e < 2; ++e) {
        const double a = sc.g.depthUm(out[e], j) > 0 ? sc.g.surfaceUm(out[e], j) * 1e-6 : std::nan("");
        const double b = swedbg::BoxColumnLevelM(sc.c, in[e], j);
        if (std::isnan(a) || std::isnan(b)) continue;
        L.sum[e][0] += a; L.sq[e][0] += a * a; L.sum[e][1] += b; L.sq[e][1] += b * b; L.step[e] += b - a;
    }
    ++L.n;
}

void DefineSlosh(ScenarioDef& s, char id) {
    s.tags = { "water", "visual" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day", "--no-hud", "--record-on-cue", "--record-every", "1", "--frames", std::to_string(kSloshFrames), "--record-time-dt", std::to_string(kSloshTicksPerFrame / 40.0) }; // labels in sim seconds (#4176): 10 ticks x 25 ms a frame
    s.timeout = 420.0;
    s.needsRender = true;
    s.env = { { "RAYLIBGAME_SWE_DEBUG", "1" } };
    s.step("place the S0 scene", 30.0, [id](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        L = Slosh{};
        if (const char* v = std::getenv("SWE_SLOSH_T0_S")) L.t0 = std::max(0.0, atof(v));
        if (const char* v = std::getenv("SWE_SLOSH_SCALE_MM")) L.scaleM = std::max(0.1, atof(v)) * 1e-3;
        S.sc = swe::MakeScene(id);
        if (!S.sc) { c.fail("no such scene"); return true; }
        S.feet = c.body->toLocalD(player.position).toFloat();
        S.up = Vector3Normalize(S.feet);
        L.ffTicks = (int)std::lround(L.t0 * 40);
        swedbg::Load(&S.sc->g);
        swedbg::Load3D(&S.sc->c, S.sc->ox, S.sc->oy);
        swedbg::SetSeamOverlay(true);
        swedbg::SetFallingSheet(true);
        swedbg::SetDeviation(true, (float)L.scaleM, 30.0f);
        swedbg::Place(Vector3Add(S.feet, Vector3Scale(S.up, 3.0f)), S.up, &S.place);
        c.note(TextFormat("slosh %s: fast-forward to %.0f s, then %d frames of %.2f s; deviation saturates at %.0f mm",
                          S.sc->name.c_str(), L.t0, kSloshFrames, kSloshTicksPerFrame / 40.0, L.scaleM * 1e3));
        return true;
    });
    auto advance = [id](int ticks) {
        swe::SceneRig& sc = *S.sc;
        for (int q = 0; q < ticks; ++q, ++S.tick) {
            swe::SceneEvents(sc, id, S.tick);
            sc.s.step(25000);
            S.worstLedger = std::max<int64_t>(S.worstLedger, std::llabs(sc.g.massErrorUm()) + std::llabs(sc.c.massErrorUm()));
            S.worstSeam = std::max<int64_t>(S.worstSeam, std::llabs(sc.s.seamErrorUm()));
            if (S.tick >= L.ffTicks - 120 * 40) swedbg::Track(25000); // the running mean: the last 120 s (4 time constants)
            if (S.tick >= L.ffTicks - 40 * 40) SampleSeams(sc);
        }
    };
    auto aim = [id](ScenarioCtx& c) { // a side camera from the south (-y), just over the water, a few metres out
        swe::SceneRig& sc = *S.sc;
        const float dx = sc.g.config().cellMm * 1e-3f;
        // E: the fall and the pool seam (x 28); F: the river's inflow seam (x 25), its surface at ~3.3 m
        const float x = id == 'E' ? (sc.ox + 6.5f) * dx : sc.ox * dx;
        const float z = id == 'E' ? 2.0f : 3.25f;
        const float back = id == 'E' ? 7.0f : 4.5f;
        const Vector3 eye{ x, -back, z + (id == 'E' ? 1.5f : 0.6f) }, at{ x, 2.0f, z };
        c.camera(Vector3Transform(eye, S.place), Vector3Transform(at, S.place), S.up);
    };
    s.step("fast-forward to t0", 300.0, [advance, aim](ScenarioCtx& c) {
        aim(c);
        c.waitingFor("the sim to reach t0");
        advance(std::min(2000, L.ffTicks - S.tick));
        if (S.tick < L.ffTicks) return false;
        swedbg::Step(0);
        c.cue();
        return true;
    });
    s.step("record the slosh", 300.0, [advance, aim](ScenarioCtx& c) {
        aim(c);
        c.waitingFor("the 12 s window");
        if (swedbg::DrawCount() == L.lastDraw) return false; // once per rendered (recorded) frame, not per update
        L.lastDraw = swedbg::DrawCount();
        advance(kSloshTicksPerFrame);
        swedbg::Step(0);
        return ++L.frame >= kSloshFrames + 2; // two spare: the recorder starts a frame after the cue
    });
    s.step("report", 10.0, [](ScenarioCtx& c) {
        swe::SceneRig& sc = *S.sc;
        const char* side[2] = { "west", "east" };
        for (int e = 0; e < 2 && L.n > 0; ++e) {
            double rms[2];
            for (int q = 0; q < 2; ++q) { const double m = L.sum[e][q] / L.n; rms[q] = std::sqrt(std::max(0.0, L.sq[e][q] / L.n - m * m)); }
            c.note(TextFormat("%s %s seam, row %d, %.0f-%.0f s (%d samples): 2D level %.4f m rms %.2f mm, box level %.4f m "
                              "rms %.2f mm, mean step (box - 2D) %+.2f mm", sc.name.c_str(), side[e], sc.c.ny() / 2,
                              L.t0 - 40, sc.g.timeUs() * 1e-6, L.n, L.sum[e][0] / L.n, rms[0] * 1e3, L.sum[e][1] / L.n,
                              rms[1] * 1e3, L.step[e] / L.n * 1e3));
        }
        c.check("RAYLIBGAME_SWE_DEBUG is on", swedbg::Active());
        c.eq("mass error, 2D + 3D, worst over every tick (um)", (double)S.worstLedger, 0.0);
        c.eq("seam ledger 2D seam + 3D ports, worst over every tick (um)", (double)S.worstSeam, 0.0);
        c.gt("2D columns coloured by deviation", (double)swedbg::View().dev2d.size(), 0.0);
        c.gt("seam samples", (double)L.n, 0.0);
        return true;
    });
}
} // namespace

// water/swe-debug-e-ipbf (#4210 pass e): scene E with the box drawn as IPBF particles (Ipbf::SceneE: the same box
// geometry, the river's 3 m^3/s in over the cliff, the pool held by a sill at 1 m) instead of the S0 cells. The 2D grid
// around it is S0's coupled scene E as in water/swe-debug-e (its box steps but is not drawn). 30 s of sim (the solver
// costs about 15 ms a 1/60 s step on 4 threads) over 40 frames, the camera as swe-debug-e's. Gates: the particle count
// is exact (added - removed == count), the jet falls (a particle faster than 8 m/s downward), the pool holds.
struct IpbfRun {
    std::unique_ptr<Ipbf::SceneE> e;
    std::unique_ptr<JobSystem> js;
    int64_t simUs = 0, ipbfUs = 0;
    int countErr = 0;
    float fastest = 0;
} P;

void DefineIpbfE(ScenarioDef& s) {
    s.tags = { "water", "visual" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day", "--no-hud", "--record-on-cue", "--record-every", "1", "--frames", "40" }; // software GL draws 6000+ cubes slowly
    s.timeout = 300.0;
    s.needsRender = true;
    s.env = { { "RAYLIBGAME_SWE_DEBUG", "1" } };
    s.step("place scene E and its IPBF box", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        P = IpbfRun{};
        S.sc = swe::MakeScene('E');
        {   // (pass i) RAYLIBGAME_IPBF_TRIO=1: the damping trio (XSPH 1.0, epsRel 6, paper damping 0.3) for an A/B capture
            Ipbf::SolverConfig cfg;
            const char* trio = std::getenv("RAYLIBGAME_IPBF_TRIO");
            if (trio && trio[0] == '1') Ipbf::ApplyDampingTrio(cfg);
            if (trio && trio[0] == 's') cfg.settleSteps = 30; // the trio on settled water only
            if (trio && trio[0] == '0') { cfg.xsphMode = 0; cfg.laneSum = 0; cfg.blendRate = 0.f; } // the pre-#4210 defaults, for an A/B
            P.e = std::make_unique<Ipbf::SceneE>(cfg);
            c.note(TextFormat("IPBF config: %s", trio && trio[0] == '1' ? "damping trio" : trio && trio[0] == 's' ? "settled trio" : trio && trio[0] == '0' ? "legacy (no blend, XSPH grid walk, scalar sums)" : "defaults (XSPH list, AVX2 lanes, trio blend)"));
        }
        P.js = std::make_unique<JobSystem>(3);
        P.e->s.setJobs(P.js.get());
        S.feet = c.body->toLocalD(player.position).toFloat();
        S.up = Vector3Normalize(S.feet);
        S.ticks = 30 * 40;
        S.perFrame = (S.ticks + 39) / 40; // 40 rendered frames, 0.75 s of sim each
        swedbg::Load(&S.sc->g);
        swedbg::Load3D(nullptr, 0, 0);
        swedbg::LoadParticles(&P.e->s, S.sc->ox, S.sc->oy, S.sc->c.floorUm(0) * 1e-6f);
        swedbg::SetSeamOverlay(false);
        swedbg::Place(Vector3Add(S.feet, Vector3Scale(S.up, 3.0f)), S.up, &S.place);
        swedbg::Step(0);
        c.note(TextFormat("IPBF scene E: %d particles at the start; 30 s in %d ticks, %d per frame", P.e->s.count(), S.ticks, S.perFrame));
        c.cue();
        return true;
    });
    s.step("run", 240.0, [](ScenarioCtx& c) {
        swe::SceneRig& sc = *S.sc;
        const float dx = sc.g.config().cellMm * 1e-3f;
        const float bw = sc.c.nx() * dx, bh = sc.c.ny() * dx, top = sc.c.floorUm(sc.c.nz()) * 1e-6f;
        const float D = std::max(14.0f, std::max({ bw, bh, top - sc.c.floorUm(0) * 1e-6f }) * 1.9f + 8.0f);
        const Vector3 mid{ sc.ox * dx + bw * 0.5f, sc.oy * dx + bh * 0.5f, top * 0.4f };
        const Vector3 eye{ mid.x + 0.6f * D, mid.y - 0.8f * D, mid.z + 0.55f * D };
        c.camera(Vector3Transform(eye, S.place), Vector3Transform(mid, S.place), S.up);
        c.waitingFor("30 s of sim");
        for (int q = 0; q < S.perFrame && S.tick < S.ticks; ++q, ++S.tick) {
            swe::SceneEvents(sc, 'E', S.tick);
            sc.s.step(25000);
            P.simUs += 25000;
            while (P.ipbfUs < P.simUs) {
                P.e->step();
                P.ipbfUs += (int64_t)std::lround(Ipbf::kDt * 1e6);
                if (P.e->s.added() - P.e->s.removed() != P.e->s.count()) ++P.countErr;
            }
        }
        for (const Ipbf::Vec3& v : P.e->s.velocities()) P.fastest = std::max(P.fastest, -v.z);
        swedbg::Step(25000);
        return S.tick >= S.ticks;
    });
    s.step("report", 10.0, [](ScenarioCtx& c) {
        int pool = 0;
        for (const Ipbf::Vec3& p : P.e->s.positions()) pool += p.x >= 3.f && p.z < 2.f;
        c.note(TextFormat("IPBF scene E after 30 s: %d particles (added %lld, removed %lld), %d in the pool below 2 m, fastest fall %.2f m/s",
                          P.e->s.count(), (long long)P.e->s.added(), (long long)P.e->s.removed(), pool, P.fastest));
        c.check("RAYLIBGAME_SWE_DEBUG is on", swedbg::Active());
        c.eq("steps where added - removed != count", (double)P.countErr, 0.0);
        c.eq("the view's particle cubes equal the particles", (double)swedbg::View().particles.size(), (double)P.e->s.count());
        c.gt("the jet's fastest downward speed (m/s)", P.fastest, 8.0);
        c.gt("particles in the pool below 2 m (the 1 m start: 3840)", (double)pool, 3000.0);
        swedbg::LoadParticles(nullptr, 0, 0, 0.f);
        P = IpbfRun{};
        return true;
    });
}

SCENARIO("water/swe-slosh-e") { DefineSlosh(s, 'E'); }
SCENARIO("water/swe-slosh-f") { DefineSlosh(s, 'F'); }
SCENARIO("water/swe-debug-e") { Define(s, 'E'); }
SCENARIO("water/swe-debug-e-ipbf") { DefineIpbfE(s); }
SCENARIO("water/swe-debug-f") { Define(s, 'F'); }
SCENARIO("water/swe-debug-g") { Define(s, 'G'); }
SCENARIO("water/swe-debug-h") { Define(s, 'H'); }
