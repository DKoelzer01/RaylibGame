// factory/pipe-one-tank-loop (#3682): a hand pump over a pit of water in the sandbox, seven outlets on its pipes pouring
// back into the pit. The closed loop must not drift: the fluid sim's own ledger counts as many fill units poured as taken,
// exactly, though a pass's water does not divide by seven.
// -s0 (#5854): the same rig with "S0 only", on flat dry land of a planet. S0 has no taken and poured counters, so it asks:
// mass error 0, and the window's total (less rivers and evaporation) unchanged to 100 ml while at least as much water went
// round as the old claim asks (2000 fill units).
#include "s0_pit_rig.h"
#include "s0_settle.h"
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "fluid.h"
#include "plots.h"
#include "terraintool.h"
#include "waterfield.h"
#include "waterworks.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <string>

namespace {
Plot* plot = nullptr;
uint64_t bodyId = 0;
int pump = -1;
Vector3 pit{}; // body-local: the pit's middle, under the pump
long long poured0 = 0, taken0 = 0;
long long ml0 = 0;
Vector3 site{};     // S0: direction of the flat ground
s0rig::Water wet0;  // S0: the water before the pumping
constexpr double kRoundM3 = 2000 * 0.015625 / 255.0; // the old claim's 2000 fill units
constexpr long long kKeptUm = 100;                   // 100 ml: a fill unit and its rests stay in the pipes' tank

bool Place(ScenarioCtx& c, PartType t, Int3 at) { return BuildTool_Place(*c.body, *plot, { t, at, 0, 0 }, false); }
long long Units(double m3) { return llround(m3 * 255.0 / WaterField::CellVolume()); }
void LookAtPump(ScenarioCtx& c) { c.camera(plot->toBody({ 6.5f, 4.0f, -5.0f }), plot->toBody({ 3.0f, 0.0f, 0.8f }), plot->up); }

void Run(ScenarioDef& s, bool s0) {
    s.tags = { "factory", "machines", "fluid" };
    s.world = s0 ? ScenarioWorld::Planet : ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = s0 ? 1500.0 : 150.0;
    if (s0) {
        s.record = false;
        s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" }, { "RAYLIBGAME_WEATHER_FORCE", "0" } };
        s.step("stand on flat dry land", 120.0, [](ScenarioCtx& c) {
            c.waitingFor("an idle world");
            if (c.T < 1.0 || !WorldIdle()) return false;
            c.check("S0 only owns this planet", s0world::Only() && s0world::Owns(*c.body));
            if (!c.check("flat dry land found", s0rig::FlatDry(c, site))) { c.fail("no site"); return true; }
            s0rig::Stand(c, site);
            return true;
        });
        s.step("the S0 window is in", 300.0, [](ScenarioCtx& c) {
            c.waitingForWall("the S0 window round the player");
            return WorldIdle() && s0rig::WindowOver(*c.body, Vector3Scale(site, c.field->radius + c.field->elevation(site) + 0.5f));
        });
    }
    s.step("a hand pump over a pit, seven outlets on its pipes", 30.0, [s0](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        terrainTool.creative = true;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 at = s0 ? site : Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 6.0f)));
        const Vector3 ground = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        bodyId = c.body->id;
        pit = plot->toBody({ 1.5f, -1.6f, 0.5f }); // as factory/rotary-pump digs it
        ApplyTerrainEdit(*c.body, TerrainEdit{ pit, 2.2f, -1.0f, true }, EditCause::Test);
        bool ok = Place(c, PartType::HandPump, { 0, 0, 0 }); // x and z 0..1
        for (int x = 2; x <= 8; ++x) ok = ok && Place(c, PartType::Pipe, { x, 0, 0 }) && Place(c, PartType::Outlet, { x, 0, 1 });
        pump = plot->partAt({ 0, 0, 0 });
        if (!c.check("a hand pump, seven pipes and seven outlets placed", ok && pump >= 0)) return true;
        LookAtPump(c);
        Factory::Sync(c.world);
        return true;
    });
    s.step("pour 3 m^3 into the pit", 60.0, [s0](ScenarioCtx& c) {
        LookAtPump(c);
        c.waitingFor("the pit dug (an idle world)");
        if (c.t < 5.0 || !WorldIdle()) return false;
        if (s0) {
            if (s0world::Active()->waitingBlocks() != 0) return false;
            const s0rig::Water dry = s0rig::Measure(Vector3Normalize(pit));
            s0rig::AllRead(c, dry);
            c.check("the pit is dry before the pour", dry.pitUm < 10000, std::to_string(dry.pitUm) + " um");
        }
        const float got = s0water::Pour(*c.body, plot->toBody({ 1.5f, -1.2f, -0.6f }), 3.0f);
        c.near("3 m^3 accepted (m^3)", got, 3.0, 0.001);
        return true;
    });
    s.step("the water settles", s0 ? 900.0 : 60.0, [s0](ScenarioCtx& c) {
        LookAtPump(c);
        if (s0) {
            static s0settle::Still still;
            if (!still(c, *c.body, plot->toBody({ 1.5f, -3.0f, 0.5f }))) return false;
        } else if (c.t < 6.0) return false;
        if (s0) {
            wet0 = s0rig::Measure(Vector3Normalize(pit));
            ml0 = Waterworks_Stats().pumpedMl;
            s0rig::AllRead(c, wet0);
            c.note(TextFormat("RESULT pit %.6f m^3, mass error %lld um", (double)wet0.pitUm * 1e-6, (long long)wet0.errorUm));
            c.gt("the pit holds water (m^3)", (double)wet0.pitUm * 1e-6, 1.0);
            return true;
        }
        const Fluid::Ledger l = Fluid::GetLedger();
        poured0 = Units(l.poured);
        taken0 = Units(l.taken) + Units(l.takenFree);
        ml0 = Waterworks_Stats().pumpedMl;
        c.gt("the pit holds water (m^3)", Fluid::WaterAt(*c.body, pit, 3.0f), 1.0);
        return true;
    });
    s.step("ten seconds of hand pumping round the loop", 20.0, [](ScenarioCtx& c) {
        LookAtPump(c);
        if (c.t >= 10.0) return true;
        Waterworks_HandPump(bodyId, plot->id, pump, 1.0f); // held: at most a pass's worth waits
        return false;
    });
    s.step("poured back exactly what was taken", 90.0, [s0](ScenarioCtx& c) {
        LookAtPump(c);
        if (c.t < (s0 ? 15.0 : 3.0)) return false; // queued takes and pours reach the sim
        if (s0) {
            c.waitingForWall("the pump's uncollected water to go back");
            if (s0world::Active()->heldUm() != 0) return false;
            const s0rig::Water w = s0rig::Measure(Vector3Normalize(pit));
            s0rig::AllRead(c, w);
            const double pumped = (double)(Waterworks_Stats().pumpedMl - ml0) * 1e-6;
            const long long window = (w.totalUm - wet0.totalUm) - (w.naturalUm - wet0.naturalUm);
            c.note(TextFormat("RESULT pumped %.6f m^3; window total less rivers and evaporation %+lld um (natural %+lld); pit %.6f -> %.6f m^3; "
                              "error %lld um", pumped, window, (long long)(w.naturalUm - wet0.naturalUm), (double)wet0.pitUm * 1e-6,
                              (double)w.pitUm * 1e-6, (long long)w.errorUm));
            c.gt("several passes went round (m^3)", pumped, kRoundM3);
            c.check("what was taken was poured back (um)", std::llabs(window) <= kKeptUm, std::to_string(window));
            c.check("S0 mass error 0", w.errorUm == 0, std::to_string(w.errorUm));
            return true;
        }
        const Fluid::Ledger l = Fluid::GetLedger();
        const long long poured = Units(l.poured) - poured0, taken = Units(l.taken) + Units(l.takenFree) - taken0;
        const long long ml = Waterworks_Stats().pumpedMl - ml0;
        c.note(TextFormat("taken %lld units, poured %lld units, pumped %lld ml", taken, poured, ml));
        c.gt("several passes went round (units)", (double)taken, 2000.0);
        c.eq("fill units poured minus taken", (int)(poured - taken), 0);
        return true;
    });
}
}

SCENARIO("factory/pipe-one-tank-loop") { Run(s, false); }
SCENARIO("factory/pipe-one-tank-loop-s0") { Run(s, true); }
