// magic/spell-bench (#2596; the spell grammar #2578, PR F1): what the spell machinery costs per call, as metrics only (no gate:
// the one check says both numbers are finite and above zero). RAYLIBGAME_MAGIC=1 and RAYLIBGAME_MAGIC_ALL=1.
// The program is the fullest scepter spell this file can write and still have the compiler accept it (16 graph nodes, three
// steps, 806 / 553 / 168 tenths of a 1000 pool, an if-free graph so the tables are all that is read):
//   step 0: Repeat 2 -> Twin -> [Touch Burn, on hit -> Self Heal] and [Self Heal]
//   step 1: Touch Burn, on hit -> Echo 3
//   step 2: Power -> Touch Bleed
//   g1/rt,rp:2,tw,to,bu,oh,se,he,se,he,to,bu,oh,ec:3,pw,to,bl/0.0-1,0.1-10,0.2-14,1.0-2,2.0-3,2.1-8,3.0-4,3.1-5,5.0-6,6.0-7,8.0-9,10.0-11,10.1-12,12.0-13,14.0-15,15.0-16
// (a) parse + compile of that text 1000 times through SpellGraph_Parse and Spell_Compile directly (not the plan cache): the
//     microseconds each.
// (b) SpellRun_Step with 64 live instances (8 made-up casters x kSpellInstancesPerCaster = 8; each instance is started afresh
//     before a step, outside the timing, from the three steps in turn) on a private SpellRun and a do-nothing world (Touch
//     misses), averaged over 120 steps: the milliseconds a step takes.
#include "scenario.h"
#include "foci.h"
#include "spellcompile.h"
#include "spellgraph.h"
#include "spellhost.h"
#include "spellrun.h"
#include "spelltokens.h"
#include "world.h"
#include <chrono>
#include <cmath>
#include <memory>
#include <string>

namespace {
const char* kFullest = "g1/rt,rp:2,tw,to,bu,oh,se,he,se,he,to,bu,oh,ec:3,pw,to,bl/0.0-1,0.1-10,0.2-14,1.0-2,2.0-3,2.1-8,3.0-4,3.1-5,5.0-6,6.0-7,8.0-9,10.0-11,10.1-12,12.0-13,14.0-15,15.0-16";

struct NullWorld : SpellWorldApi {
    bool Alive(uint64_t) override { return true; }
    void Aim(uint64_t, DVec3& eye, Vector3& dir) override { eye = DVec3{}; dir = Vector3{ 0.0f, 0.0f, 1.0f }; }
    bool Touch(const SpellCtx& from, float, SpellTarget& hit, DVec3& at) override { hit = SpellTarget{}; at = from.origin; return false; }
    bool Test(const SpellCtx&, SpellCond) override { return false; }
    void Apply(const SpellCtx&, const SpellTarget&, const DVec3&, int, int, uint32_t) override {}
    void Refund(uint64_t, int, float, uint32_t, int) override {}
};

double Us(std::chrono::steady_clock::time_point a, std::chrono::steady_clock::time_point b) { return std::chrono::duration<double, std::micro>(b - a).count(); } // wall-clock: a timing metric
}

SCENARIO("magic/spell-bench") {
    s.tags = { "magic", "perf" };
    s.world = ScenarioWorld::Sandbox;
    s.env = { { "RAYLIBGAME_MAGIC", "1" }, { "RAYLIBGAME_MAGIC_ALL", "1" } };
    s.timeout = 90.0;
    s.record = false;

    s.step("parse + compile, and the interpreter", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!c.check("the spell tables load", SpellHost_EnsureTables())) { c.fail("no tables"); return true; }
        const int scepter = Foci_Find("scepter");
        if (!c.check("a scepter exists", scepter >= 0)) { c.fail("no scepter"); return true; }
        const FocusType& focus = Foci_Types()[scepter];

        // (a) parse + compile 1000 times.
        SpellGraph g;
        std::string err;
        if (!c.check("the fullest graph parses", SpellGraph_Parse(kFullest, g, &err), err)) { c.fail("bad graph"); return true; }
        SpellPlan plan;
        std::vector<SpellIssue> issues;
        CompileInput in; in.graph = &g; in.focus = &focus; in.unlocked = nullptr; in.poolMaxTenths = 1000;
        if (!c.check("the fullest graph compiles for a scepter", Spell_Compile(in, plan, issues), issues.empty() ? "" : issues[0].text)) { c.fail("does not compile"); return true; }
        c.note("the plan: " + std::to_string(plan.nodes.size()) + " nodes, " + std::to_string(plan.steps.size()) + " steps, " + std::to_string(g.nodes.size()) + " graph nodes");
        constexpr int kCompiles = 1000;
        int okCount = 0;
        const auto t0 = std::chrono::steady_clock::now(); // wall-clock: a timing metric
        for (int i = 0; i < kCompiles; ++i) {
            SpellGraph gi;
            SpellPlan pi;
            std::vector<SpellIssue> ii;
            CompileInput inI; inI.graph = &gi; inI.focus = &focus; inI.unlocked = nullptr; inI.poolMaxTenths = 1000;
            if (SpellGraph_Parse(kFullest, gi) && Spell_Compile(inI, pi, ii)) ++okCount;
        }
        const auto t1 = std::chrono::steady_clock::now(); // wall-clock: a timing metric
        const double usPerCompile = Us(t0, t1) / kCompiles;
        c.eq("every parse + compile succeeded", okCount, kCompiles);
        c.metric("spell parse + compile (fullest scepter graph)", usPerCompile, "us", true);

        // (b) the interpreter with 64 live instances.
        const std::shared_ptr<const SpellPlan> shared = std::make_shared<SpellPlan>(plan);
        SpellRun* run = SpellRun_Create(1);
        NullWorld api;
        constexpr int kCasters = 8, kSteps = 120;
        double totalUs = 0.0;
        int liveMin = 1 << 20;
        long long tick = 1000;
        int next = 0;
        for (int st = 0; st < kSteps; ++st, ++tick) {
            for (int k = 0; k < kCasters; ++k) {   // top every caster up to 8 live instances (not timed)
                const uint64_t caster = 5000 + k;
                SpellCtx ctx; ctx.caster = caster; ctx.body = 1;
                while (SpellRun_Live(*run, caster) < kSpellInstancesPerCaster) {
                    const int step = next++ % (int)shared->steps.size();
                    const std::vector<int8_t> decided = SpellRun_Decide(*shared, step, -1, ctx, api);
                    SpellRun_Start(*run, shared, step, ctx, decided, 1.0f, tick);
                }
            }
            int live = 0;
            for (int k = 0; k < kCasters; ++k) live += SpellRun_Live(*run, 5000 + k);
            if (live < liveMin) liveMin = live;
            const auto a = std::chrono::steady_clock::now(); // wall-clock: a timing metric
            SpellRun_Step(*run, tick, api);
            const auto b = std::chrono::steady_clock::now(); // wall-clock: a timing metric
            totalUs += Us(a, b);
        }
        SpellRun_Destroy(run);
        const double msPerStep = totalUs / kSteps / 1000.0;
        c.eq("live instances before each step", liveMin, kCasters * kSpellInstancesPerCaster);
        c.metric("SpellRun_Step with 64 live instances", msPerStep, "ms", true);
        c.check("both timings are finite and above zero", std::isfinite(usPerCompile) && usPerCompile > 0.0 && std::isfinite(msPerStep) && msPerStep > 0.0,
                "compile " + std::to_string(usPerCompile) + " us, step " + std::to_string(msPerStep) + " ms");
        return true;
    });
}
