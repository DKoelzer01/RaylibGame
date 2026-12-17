// water/contact-dig-bank-s0, -ipbf (#4210): one dug bank spot (a 8 x 12 x 6 m box over a 1 m bed heightfield: rock
// where the bed reaches, water filled to 2 m) as the S0 cells and, in the ipbf twin, as IPBF particles over the same
// bed plugged in as Domain::sdf. Both run against the game's debug view (swedbg.h, RAYLIBGAME_SWE_DEBUG=1) and report
// the terrain contact gap per column (User ruling 12-15: median <= 0.5 and p95 <= 1 particle spacing, the same for the
// cells and the particles alike). The scenario owns the set-up and steps it; swedbg only reads.
#include "scenario.h"
#include "player.h"
#include "world.h"
#include "swe3d.h"
#include "ipbf_solver.h"
#include "ipbf_terrain.h"
#include "jobsystem.h"
#include "swe_scenes.h"
#include "swedbg.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <memory>
#include <vector>

namespace {

struct Spot {
    const char* name;
    int nx, ny, nz;                 // cells along x, y and z (1 m cells)
    std::function<float(float, float)> bed; // bed height, m, at a sample (x, y)
    int64_t levelUm;                // the water filled to, um
    int s0Ticks, ipbfSteps;         // ticks of 25 ms (S0) and IPBF steps to run
    float xMin, xMax, zMax;         // the reported columns: x in [xMin, xMax) m, z < zMax m
};

Ipbf::Heightfield BedHf(const Spot& sp) {
    Ipbf::Heightfield hf;
    hf.cell = 1.f; hf.x0 = 0.f; hf.y0 = 0.f;
    hf.nx = sp.nx + 1; hf.ny = sp.ny + 1;
    for (int j = 0; j < hf.ny; ++j)
        for (int i = 0; i < hf.nx; ++i) hf.h.push_back(sp.bed((float)i, (float)j));
    return hf;
}

std::unique_ptr<swe::SceneRig> MakeRig(const Spot& sp, const Ipbf::Heightfield& hf) {
    swe::Config c2{ sp.nx, sp.ny };
    swe::Config3 c3;
    c3.nx = sp.nx; c3.ny = sp.ny; c3.nz = sp.nz;
    auto rig = std::make_unique<swe::SceneRig>("contact", c2, c3, 0, 0, 0.0);
    for (int k = 0; k < sp.nz; ++k)
        for (int j = 0; j < sp.ny; ++j)
            for (int i = 0; i < sp.nx; ++i)
                if (k + 0.5f < hf.height(i + 0.5f, j + 0.5f)) rig->c.setSolid(i, j, k, true);
    rig->c.fillToLevelUm(sp.levelUm);
    return rig;
}

Ipbf::Solver MakeSolver(const Ipbf::Domain& d) {
    Ipbf::SolverConfig cfg;
    const char* trio = std::getenv("RAYLIBGAME_IPBF_TRIO");
    if (trio && trio[0] == '1') Ipbf::ApplyDampingTrio(cfg);
    if (trio && trio[0] == 's') cfg.settleSteps = 30;
    if (trio && trio[0] == '0') { cfg.xsphMode = 0; cfg.laneSum = 0; cfg.blendRate = 0.f; }
    return Ipbf::Solver(d, cfg);
}

void Aim(ScenarioCtx& c, const swe::SceneRig& sc, const Matrix& place, const Vector3& up) {
    const float dx = sc.g.config().cellMm * 1e-3f;
    const float bw = sc.c.nx() * dx, bh = sc.c.ny() * dx, top = sc.c.floorUm(sc.c.nz()) * 1e-6f;
    const float D = std::max(14.0f, std::max({ bw, bh, top - sc.c.floorUm(0) * 1e-6f }) * 1.9f + 8.0f);
    const Vector3 mid{ sc.ox * dx + bw * 0.5f, sc.oy * dx + bh * 0.5f, top * 0.4f };
    const Vector3 eye{ mid.x + 0.6f * D, mid.y - 0.8f * D, mid.z + 0.55f * D };
    c.camera(Vector3Transform(eye, place), Vector3Transform(mid, place), up);
}

Ipbf::ContactGapStats CellGaps(const swe::Cells& cells, const Ipbf::Heightfield& hf, const Spot& sp) {
    std::vector<float> gaps;
    for (int j = 0; j < sp.ny; ++j)
        for (int i = (int)sp.xMin; i < (int)sp.xMax; ++i)
            for (int k = 0; k < sp.nz; ++k)
                if (!cells.solid(i, j, k) && cells.fillUm(i, j, k) > 0) {
                    gaps.push_back(std::fabs((double)cells.floorUm(k) * 1e-6 - hf.height(i + 0.5f, j + 0.5f)));
                    break;
                }
    return Ipbf::GapStats(std::move(gaps), Ipbf::kSpacing);
}

void NoteGap(ScenarioCtx& c, const char* what, const Ipbf::ContactGapStats& g) {
    // Both spacings, labelled: 0.12 m is the report's reference spacing, Ipbf::kSpacing (0.25 m) the particle spacing
    c.note(TextFormat("%s: %d columns, |gap| median %.3f p95 %.3f max %.3f m; over 0.12 m: %.2f / %.2f; over 0.25 m "
                      "(Ipbf::kSpacing): %.2f / %.2f", what, g.columns, g.median, g.p95, g.max, g.median / 0.12f,
                      g.p95 / 0.12f, g.median / Ipbf::kSpacing, g.p95 / Ipbf::kSpacing));
}

struct CSt {
    Vector3 feet{}, up{ 0, 1, 0 };
    Matrix place{};
    std::unique_ptr<swe::SceneRig> rig;
    Ipbf::Heightfield hf;
    std::function<float(Ipbf::Vec3, Ipbf::Vec3*)> sdf;
    std::unique_ptr<Ipbf::Solver> solver;
    std::unique_ptr<JobSystem> js;
    int tick = 0, ticks = 0, perFrame = 1;
    int64_t simUs = 0, ipbfUs = 0;
    float acc = 0.f, slot = 0.f;
};
CSt C;

void DefineContact(ScenarioDef& s, Spot sp, bool ipbf) {
    s.tags = { "water", "visual" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day", "--no-hud", "--record-on-cue", "--record-every", "3", "--frames", ipbf ? "20" : "40" };
    s.timeout = 180.0;
    s.needsRender = true;
    s.env = { { "RAYLIBGAME_SWE_DEBUG", "1" } };
    s.step("place the contact spot", 30.0, [sp, ipbf](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        C = CSt{};
        C.hf = BedHf(sp);
        C.rig = MakeRig(sp, C.hf);
        C.feet = c.body->toLocalD(player.position).toFloat();
        C.up = Vector3Normalize(C.feet);
        if (ipbf) {
            Ipbf::Domain d;
            d.nx = sp.nx; d.ny = sp.ny; d.nz = sp.nz;
            d.solid.resize((size_t)sp.nx * sp.ny * sp.nz);
            for (int k = 0; k < sp.nz; ++k)
                for (int j = 0; j < sp.ny; ++j)
                    for (int i = 0; i < sp.nx; ++i)
                        if (k + 0.5f < C.hf.height(i + 0.5f, j + 0.5f)) d.solid[((size_t)k * sp.ny + j) * sp.nx + i] = 1;
            d.sdf = Ipbf::MakeHeightfieldSdf(C.hf);
            C.sdf = d.sdf;
            C.solver = std::make_unique<Ipbf::Solver>(MakeSolver(d));
            C.js = std::make_unique<JobSystem>(3);
            C.solver->setJobs(C.js.get());
            Ipbf::Vec3 nrm{ 0, 0, 0 };
            for (float z = Ipbf::kSpacing / 2; z < (float)sp.levelUm * 1e-6f; z += Ipbf::kSpacing)
                for (float y = Ipbf::kSpacing / 2; y < (float)sp.ny; y += Ipbf::kSpacing)
                    for (float x = Ipbf::kSpacing / 2; x < (float)sp.nx; x += Ipbf::kSpacing)
                        if (d.sdf(Ipbf::Vec3{ x, y, z }, &nrm) >= 0.5f * Ipbf::kSpacing)
                            C.solver->add(Ipbf::Vec3{ x, y, z }, Ipbf::Vec3{ 0, 0, 0 });
        }
        swedbg::Load(&C.rig->g);
        if (ipbf) {
            swedbg::Load3D(nullptr, 0, 0);
            swedbg::LoadParticles(C.solver.get(), 0, 0, 0.f);
        } else {
            swedbg::Load3D(&C.rig->c, 0, 0);
        }
        swedbg::SetSeamOverlay(false);
        swedbg::Place(Vector3Add(C.feet, Vector3Scale(C.up, 3.0f)), C.up, &C.place); // 3 m over the ground at the feet
        C.ticks = ipbf ? sp.ipbfSteps * 30 : sp.s0Ticks;
        // (RAYLIBGAME_CONTACT_SMALL=1) a smoke run: a quarter of the ticks, so the S0/IPBF pairs pass fast in sandbox/CI
        // smoke; unset keeps the full run (the dig-bank IPBF pair is ~335 s at -O1 wall otherwise)
        const char* small = std::getenv("RAYLIBGAME_CONTACT_SMALL");
        if (small && small[0] == '1') C.ticks /= 4;
        C.perFrame = std::max(1, C.ticks / 20);
        c.note(TextFormat("contact spot %s: %d x %d x %d, level %lld um, %d ticks of 25 ms, %d per frame%s", sp.name,
                          sp.nx, sp.ny, sp.nz, (long long)sp.levelUm, C.ticks, C.perFrame,
                          ipbf ? "; IPBF particles" : "; S0 cells"));
        c.cue();
        return true;
    });
    s.step("run", 120.0, [ipbf](ScenarioCtx& c) {
        Aim(c, *C.rig, C.place, C.up);
        c.waitingFor("the spot's sim time");
        swedbg::Step(25000); // the box and the particles the place step left (the view never steps them)
        // the sim's own time: a tick steps this long and no more (the cells' CFL limit can be shorter, their
        // substeps split it), so the loop below runs the tick's steps one after the other
        const int64_t tickUs = 25000, tickDt = (tickUs + 24999) / 25000;
        for (int q = 0; q < C.perFrame && C.tick < C.ticks; ++q, ++C.tick) {
            for (int64_t rem = tickUs; rem > 0; rem -= tickDt) C.rig->s.step(tickDt);
            if (ipbf) {
                while (C.ipbfUs < C.simUs) {
                    C.solver->step();
                    C.ipbfUs += (int64_t)std::lround(Ipbf::kDt * 1e6);
                }
            }
            C.simUs += tickUs;
        }
        swedbg::Step(25000);
        return C.tick >= C.ticks;
    });
    s.step("report", 10.0, [sp, ipbf](ScenarioCtx& c) {
        const Ipbf::ContactGapStats g = ipbf ? Ipbf::ContactGap(C.solver->positions(), C.sdf, Ipbf::kSpacing, sp.xMin,
                                                             sp.xMax, sp.zMax, Ipbf::kSpacing)
                                             : CellGaps(C.rig->c, C.hf, sp);
        const double cov = ipbf ? (double)C.solver->count() : (double)swedbg::CellCount();
        NoteGap(c, sp.name, g);
        c.note(TextFormat("%s: %.0f s of sim, %d %s", sp.name, C.simUs * 1e-6, ipbf ? C.solver->count() : swedbg::CellCount(),
                          ipbf ? "particles" : "water cells drawn"));
        c.check("RAYLIBGAME_SWE_DEBUG is on", swedbg::Active());
        c.gt("contact columns reported", (double)g.columns, 0.0);
        c.gt("water reported", cov, 0.0);
        c.check("gap p95 finite and under 2 m", std::isfinite((double)g.p95) && g.p95 < 2.0);
        if (ipbf) {
            swedbg::LoadParticles(nullptr, 0, 0, 0.f);
            C.solver.reset();
        }
        return true;
    });
}

// flat pond floor at 0 m for x < 6 m and a shore rising 0.25 m per m of x to 1.0 m at x = 10 m; water filled to 0.75 m,
// so the shoreline lands mid-slope (at x = 9 m) and the wet bed meets the dry shore within one spot
Spot FlatShore() { return Spot{ "flat-shore", 10, 8, 3, [](float x, float y) { return x < 6.f ? 0.f : 0.25f * (x - 6.f); }, 750000, 200, 600, 0.f, 10.f, 1.f }; }
} // namespace

SCENARIO("water/contact-dig-bank-s0") {
    const Spot sp{ "water/contact-dig-bank-s0", 8, 12, 6,
                   [](float x, float y) { return x < 5.f ? 1.0f + 0.02f * y : 0.25f + 0.02f * y; },
                   2000000, 200, 600, 0.f, 8.f, 3.f };
    DefineContact(s, sp, false);
}
SCENARIO("water/contact-dig-bank-ipbf") {
    const Spot sp{ "water/contact-dig-bank-ipbf", 8, 12, 6,
                   [](float x, float y) { return x < 5.f ? 1.0f + 0.02f * y : 0.25f + 0.02f * y; },
                   2000000, 200, 600, 0.f, 8.f, 3.f };
    DefineContact(s, sp, true);
}
SCENARIO("water/contact-flat-shore-s0") { Spot sp = FlatShore(); sp.name = "water/contact-flat-shore-s0"; DefineContact(s, sp, false); }
SCENARIO("water/contact-flat-shore-ipbf") { Spot sp = FlatShore(); sp.name = "water/contact-flat-shore-ipbf"; DefineContact(s, sp, true); }
