// world/s0-settle-runin (#6648): a fresh first window whose 2D budget runs out opens its 3D boxes in the build and runs
// only a short 3D run-in (kSettleRunIn = 2 * kSettleStep = 80 ticks), then goes live late. On staging the same window
// runs the full budget3D 3D phase, so lastTicks3D() == 80 is red there. The opposite: a site that calms in 2D keeps the
// full 3D confirmation, so two identical builds settle identically.
#include "scenario.h"
#include "jobsystem.h"
#include "s0source.h"
#include "s0terrain.h"
#include "swe_tier.h"
#include "world.h"
#include "worldtypes.h"
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <thread>
#include <vector>

namespace {

// The settle's own measures, from src/engine/s0sites.cpp: kSettleBlock is one settle block; kSettleRunIn is
// 2 * kSettleStep (one second of 3D ticks), the run-in length this cure uses.
constexpr int kOneBlock = 1200; // one kSettleBlock
constexpr int kRunIn = 80;      // kSettleRunIn = 2 * kSettleStep

bool Build(s0sites::Site& s, int px, int py) {
    const double start = GetTime(); // wall-clock: polling a background build thread; its progress is real time, not sim time
    do {
        s.update(px, py);
        if (!s.building()) break;
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
    } while (GetTime() - start < 600.0); // wall-clock: deadline for the background build thread above
    return s.window() != nullptr;
}

uint64_t Hash(const swe::Hybrid& w, int W) {
    uint64_t h = 1469598103934665603ULL;
    for (int j = 0; j < W; ++j)
        for (int i = 0; i < W; ++i) {
            h ^= (uint64_t)(w.columnWaterUm(i, j) + 0x9e3779b97f4a7c15ULL);
            h *= 1099511628211ULL;
        }
    return h;
}

void Run(ScenarioCtx& c) {
    const std::shared_ptr<const PlanetField> field(std::shared_ptr<const PlanetField>(), c.field);
    const Vector3 dir = s0terrain::DirAt(0.0f, 0.0f, c.field->radius);
    const s0source::Region reg = s0source::FitRegion(*field, dir, 1024, 1024);
    std::string why;
    const auto src = s0source::Make(field, nullptr, reg, &why);
    if (!c.check("runin: a source", src != nullptr, why)) return;
    int px = 0, py = 0;
    if (!c.check("runin: in the region", s0source::ColumnOf(reg, dir, c.field->radius, px, py))) return;
    JobSystem js;
    s0sites::Config cfg = reg.config();
    const int W = cfg.window;

    // 2D budget of one block: it runs out before Steady can calm twice, so the run-in path must fire.
    s0sites::Config shortCfg = cfg;
    shortCfg.budget2D = kOneBlock;
    s0sites::Site site(shortCfg, src, &js);
    if (!c.check("runin: the short-budget window builds", Build(site, px, py))) return;
    std::printf("RUNIN budget2D=%d: settleTicks %d ticks3D %d late %d\n", kOneBlock, site.lastSettleTicks(), site.lastTicks3D(),
                (int)site.lastLate());
    c.check("runin: settleTicks is budget2D + run-in", site.lastSettleTicks() == kOneBlock + kRunIn,
            std::to_string(site.lastSettleTicks()));
    c.check("runin: ticks3D is the run-in only", site.lastTicks3D() == kRunIn, std::to_string(site.lastTicks3D()));
    c.check("runin: late", site.lastLate());
    bool box = false;
    for (int j = 0; j < W && !box; ++j)
        for (int i = 0; i < W; ++i)
            if (site.window()->boxAt(i, j) >= 0) { box = true; break; }
    c.check("runin: a box is open at the handover", box);
    std::printf("RUNIN handover hash %llu\n", (unsigned long long)Hash(*site.window(), W));
    for (int t = 0; t < 40; ++t) site.tick();
    c.check("runin: exact mass after 40 live ticks", site.massErrorUm() == 0, std::to_string(site.massErrorUm()));

    // No-box flow, behaviour only (14834): 512 columns west the flow asks for no box. It must go live, late,
    // with no box open and exact mass; no tick-count or hash equality with staging is required.
    s0sites::Config plainCfg = cfg;
    plainCfg.budget2D = 5 * kOneBlock;
    s0sites::Site plain(plainCfg, src, &js);
    if (!c.check("runin: plain window builds", Build(plain, px - 512, py))) return;
    std::printf("RUNIN plain: settleTicks %d ticks3D %d late %d hash %llu\n", plain.lastSettleTicks(), plain.lastTicks3D(),
                (int)plain.lastLate(), (unsigned long long)Hash(*plain.window(), W));
    c.check("runin: plain late", plain.lastLate());
    bool plainBox = false;
    for (int j = 0; j < W && !plainBox; ++j)
        for (int i = 0; i < W; ++i)
            if (plain.window()->boxAt(i, j) >= 0) { plainBox = true; break; }
    c.check("runin: plain opens no box", !plainBox);
    for (int t = 0; t < 40; ++t) plain.tick();
    c.check("runin: plain exact mass after 40 live ticks", plain.massErrorUm() == 0, std::to_string(plain.massErrorUm()));
    // Calm in 2D (full 3D confirmation, not late) is covered by the S0Sites unit test
    // ACalm2DWindowGoesLiveNotLate: no planet site in this scenario calms in 2D.

    // Determinism only: the same site built twice with the default budgets settles identically.
    s0sites::Site a(cfg, src, &js), b(cfg, src, &js);
    if (!c.check("runin: default build a", Build(a, px, py))) return;
    if (!c.check("runin: default build b", Build(b, px, py))) return;
    std::printf("RUNIN default: a settleTicks %d ticks3D %d late %d; b settleTicks %d ticks3D %d late %d\n", a.lastSettleTicks(),
                a.lastTicks3D(), (int)a.lastLate(), b.lastSettleTicks(), b.lastTicks3D(), (int)b.lastLate());
    c.check("runin: identical settleTicks", a.lastSettleTicks() == b.lastSettleTicks());
    c.check("runin: identical ticks3D", a.lastTicks3D() == b.lastTicks3D());
    c.check("runin: identical late", a.lastLate() == b.lastLate());
    c.check("runin: identical window", Hash(*a.window(), W) == Hash(*b.window(), W));
}

void Scenario(ScenarioDef& s) {
    s.tags = { "world", "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.timeout = 900.0;
    s.record = false;
    s.step("runin", 600.0, [](ScenarioCtx& c) { Run(c); return true; });
}

} // namespace

SCENARIO("world/s0-settle-runin") { Scenario(s); }
