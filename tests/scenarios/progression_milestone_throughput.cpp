// progression/milestone-throughput-switched (#3770): CheckThroughput takes a tier-1 "build throughput" milestone when the tier
// carries "gate | milestones" (outside the old tiers 3-8). A generator on a cable powers a macerator (stone 1 -> sand 2, 100
// ticks at 4 EU/t) in the sandbox at 20x: the sand line is read at the end of every finished factory second, so ~24 sand per
// factory minute = 3 sim s. Target sand 5/min over 2 minutes: every minute at 80% of 5 and the two minutes averaging 5, so
// coveredMinutes >= 2 (statSeconds >= 120, ~6 sim s) before the milestone may mark. CheckThroughput runs every 10 sim s while
// the gate is on. The same table without its gate line (tasks) never marks the tier-1 line; with it, the line marks only once
// the rate is sustained.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "plots.h"
#include "researchgate.h"
#include "survival.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <string>
#include <utility>

namespace {
Plot* plot = nullptr;
int gen = -1, mac = -1;
uint64_t bodyId = 0;
bool gateWas = false;
bool loaded = false;                        // the switched table, parsed once (a failed parse must not repeat every frame)
const char* const CONTROL = "1 | Copper | - | control\n    milestone | build throughput sand 5 2 | c\n";
const char* const SWITCHED = "1 | Copper | - | switched\n    gate | milestones\n    milestone | build throughput sand 5 2 | s\n";
// The macerator's inputs kept full and its outputs taken out (sand never stalls it), at most twice a sim second.
void Feed(ScenarioCtx& c) {
    static double last = -1e9;
    if (c.T - last < 0.5) return;
    last = c.T;
    Factory::Sync(c.world);
    const MachineView v = Factory::View(bodyId, plot->id, mac);
    if (!v.inSlots.empty()) {
        int stone = 0;
        for (const auto& s : v.inSlots) if (s.first == "stone") stone += s.second;
        if (stone < 8) Factory::Insert(bodyId, plot->id, mac, "stone", 16);
    }
    if (v.fuelSlot.second < 4) Factory::InsertFuel(bodyId, plot->id, gen, "coal", 16);
    Factory::Extract(bodyId, plot->id, mac);
}
}

SCENARIO("progression/milestone-throughput-switched") {
    s.tags = { "research", "factory", "machines" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 80.0;
    s.step("build the line", 10.0, [](ScenarioCtx& c) {
        QuestBook_SetTier(1);
        if (c.T < 1.0) return false;
        terrainTool.creative = true; // (else ResearchGate_Update locks the macerator's sand recipe against team 7's empty state)
        gateWas = ResearchGate_On();
        ResearchGate_SetOn(true);
        ResearchGate_SelectTeam(7);
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 6.0f)));
        const Vector3 ground = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        const bool placed = BuildTool_Place(*c.body, *plot, { PartType::Generator, { 0, 0, 0 }, 0 }, false)
            && BuildTool_Place(*c.body, *plot, { PartType::Cable, { 2, 0, 0 }, 0 }, false)
            && BuildTool_Place(*c.body, *plot, { PartType::Macerator, { 3, 0, 0 }, 0 }, false);
        if (!c.check("generator, cable and macerator placed", placed)) return true;
        gen = plot->partAt({ 0, 0, 0 }); mac = plot->partAt({ 3, 0, 0 }); bodyId = c.body->id;
        c.camera(Vector3Add(ground, Vector3Add(Vector3Scale(at, 2.5f), Vector3Scale(east, -3.0f))), Vector3Add(ground, Vector3Scale(at, 0.5f)), at);
        std::string error;
        if (!c.check("the control table loads", ResearchGate_LoadMilestonesText(CONTROL, error))) return true;
        Research_Team(7).milestoneDone.clear();
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        Factory::SetSpeed(20);
        Factory::InsertFuel(c.body->id, plot->id, gen, "coal", 16);
        Factory::Insert(c.body->id, plot->id, mac, "stone", 16);
        Factory::WaitTicks(2);
        return true;
    });
    s.step("control tier never marks", 22.0, [](ScenarioCtx& c) {
        QuestBook_SetTier(1);
        Feed(c);
        // (#1199) the sand line's total, made by machines; 0 when the line does not exist yet.
        long long sandMade = 0;
        {
            const FactoryStatsView v = Factory::StatsView(StatWindow::Hour, true, bodyId, plot->id);
            for (const StatLine& l : v.items) if (l.item == "sand") { sandMade = l.made; break; }
        }
        c.waitingFor(TextFormat("sand made %lld", sandMade));
        if (!(sandMade >= 40 && c.t >= 16.0)) return false; // (one CheckThroughput fire after the rate is covered)
        c.check("the macerator is really making sand", sandMade >= 40, TextFormat("%lld", sandMade));
        c.check("control tier (no gate | milestones): the throughput line never marks", Research_Team(7).milestoneDone.count({ 1, 0 }) == 0);
        return true;
    });
    s.step("switched tier marks after the rate is sustained", 20.0, [](ScenarioCtx& c) {
        QuestBook_SetTier(1);
        Feed(c);
        std::string error;
        if (!loaded) loaded = ResearchGate_LoadMilestonesText(SWITCHED, error); // (once: the parse would repeat every frame otherwise)
        if (loaded) c.check("the switched table loads", true);
        c.waitingFor("the sustained sand rate");
        if (Research_Team(7).milestoneDone.count({ 1, 0 }) != 1) return false;
        c.check("switched tier: marked only after sand 5/min held for 2 minutes", Research_Team(7).milestoneDone.count({ 1, 0 }) == 1);
        return true;
    });
    s.step("restore", 5.0, [](ScenarioCtx& c) {
        QuestBook_SetTier(1);
        ResearchGate_LoadMilestones(); // (the shipped table back)
        ResearchGate_SelectTeam(0);
        ResearchGate_SetOn(gateWas);
        Factory::SetSpeed(1);
        return true;
    });
}
