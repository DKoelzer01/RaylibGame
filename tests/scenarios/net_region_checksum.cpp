// net/region-checksum-reload (#3699): the per-region checksum table survives a save and a reload unchanged. Build a
// small world, dump the table ("before"), save, move the player 300 m away, load, dump ("after"): every line must be
// the same. So must the lines Factory::Save writes for the body (they also hold what StateHash leaves out: a machine's
// recipe pick, a campfire's fire). The world's machines hold state that stands still while ticks run, so the two sides
// compare exactly: a campfire out of fuel half way through a craft, one done with fuel ticks left, an unpowered furnace
// with ore and a picked recipe, a chest feeding a belt that leads nowhere, a chest feeding a tube into an
// unpowered macerator, a generator with banked fire after its cabled macerator's one craft, a hand crank let go with its millstone part way, an
// unpowered large macerator with claimed jobs, and an unpowered miner on a deposit. No server, no wire, no save-format change.
#include "scenario.h"
#include "belttool.h"
#include "conduit.h"
#include "factory.h"
#include "deposits.h"
#include "multiblock.h"
#include "oreveins.h"
#include "voxel.h"
#include "plots.h"
#include "rotationplot.h"
#include "player.h"
#include "world.h"
#include <algorithm>
#include <cmath>
#include <raymath.h>
#include <cstdio>
#include <filesystem>
#include <memory>
#include <set>
#include <string>
#include <vector>

namespace {
std::vector<std::string> gBefore; // the table before the save, as dump lines
std::vector<std::string> gSavedBefore; // the factory's save lines before the save, sorted
uint32_t gPlotId = 0;             // the plot the machines sit in
int gChest = -1, gHalf = -1, gDone = -1, gFurnace = -1; // part indices: chest, stalled campfire, finished campfire, furnace
int gGen = -1, gMill = -1, gCtl = -1; // part indices: the generator, the millstone, the multiblock's controller
long gLoadFrame = 0;              // the frame the load ran: the layouts reach the factory after it
// (#3699) A "region factory" line with its body id (the token after "region factory") replaced by "<body>".
std::string CompareLine(const std::string& line) {
    const std::string pre = "region factory ";
    if (line.size() > pre.size() && line.compare(0, pre.size(), pre) == 0) {
        const std::size_t sp = line.find(' ', pre.size()); // the space after the body id token
        if (sp != std::string::npos) return pre + "<body>" + line.substr(sp);
    }
    return line;
}
std::vector<std::string> SavedFactoryLines(uint64_t bodyId) {
    std::vector<std::string> out;
    // (not tmpfile(): on Windows it wants the drive's root)
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_region_checksum_factory.txt").string();
    FILE* f = std::fopen(path.c_str(), "wb+");
    if (!f) return out;
    Factory::Save(f, bodyId);
    std::rewind(f);
    std::string line;
    for (int ch = std::fgetc(f); ch != EOF; ch = std::fgetc(f)) {
        if (ch != '\n') { line += (char)ch; continue; }
        out.push_back(line);
        line.clear();
    }
    std::fclose(f);
    std::remove(path.c_str());
    std::sort(out.begin(), out.end());
    return out;
}
// The first ground point near the start, in rings of 24 m steps, with a deposit within `reach` below it (factory/drill-deposit's).
bool GroundOverDeposit(ScenarioCtx& c, float reach, Vector3& ground) {
    const Vector3 dir = c.spawnDirLocal();
    const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir)), north = Vector3CrossProduct(dir, east);
    for (int r = 2; r <= 20; ++r)
        for (int a = 0; a < 8 * r; ++a) {
            const float ang = 6.2831853f * (float)a / (float)(8 * r), d = 24.0f * (float)r;
            const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Add(Vector3Scale(east, d * cosf(ang)), Vector3Scale(north, d * sinf(ang)))));
            const Vector3 g = Vector3Scale(at, c.field->radius + c.field->elevation(at));
            VeinDeposit dep; int cx, cy, cz;
            if (c.field->depositBelow(Vector3Subtract(g, Vector3Scale(at, 1.0f)), reach, dep, cx, cy, cz)) { ground = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f); return true; }
        }
    return false;
}
// A whole large macerator with its controller at `at`, formed; its input hatch's part (-1: it did not come together).
int PlaceLargeMacerator(Plot& plot, Int3 at, int& controller) {
    const MbDef* d = Multiblock_All().find("large_macerator");
    PartType t; int m = 0;
    if (!d || !Multiblock_ItemPart("large_macerator_controller", t, m)) return -1;
    controller = plot.place(Part{ t, at, 0, (uint8_t)m });
    if (controller < 0) return -1;
    const MbResult r = Multiblock_CheckController(plot, controller);
    const MbPlan plan = Multiblock_Plan(*d, Multiblock_All(), r);
    for (size_t i = 0; i < r.cells.size(); ++i) {
        if (plan.part[i].empty() || !Multiblock_ItemPart(plan.part[i], t, m)) continue;
        plot.place(Part{ t, { r.cells[i].world.x, r.cells[i].world.y, r.cells[i].world.z }, 0, (uint8_t)m });
    }
    Multiblock_SetFormed(plot, controller, true);
    for (int i = 0; i < (int)plot.parts.size(); ++i)
        if (plot.parts[i].type == PartType::MbHatch && std::string(Multiblock_HatchKind(plot.parts[i].material)) == "item_in") return i;
    return -1;
}
// The sim fills the one watched view on its next tick: ask, tick, read.
MachineView ViewOf(uint64_t bodyId, int part) {
    Factory::View(bodyId, gPlotId, part);
    Factory::WaitTicks(2);
    return Factory::View(bodyId, gPlotId, part);
}
}
SCENARIO("net/region-checksum-reload") {
    s.tags = { "multiplayer", "net", "saves" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 180.0;
    s.step("build the world, dump the table, save, load", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        // The same small world saves/golden-write builds: a plot with a chest, and a pit 12 m along the ground from it.
        const Vector3 dir = c.spawnDirLocal();
        const float ground = c.field->radius + c.field->elevation(dir);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* plot = c.body->plots->plotFor(Vector3Scale(dir, ground + 1.0f), 0.0f, true);
        gPlotId = plot->id;
        gChest = plot->place({ PartType::Chest, { 0, 0, 0 }, 0 });
        gHalf = plot->place({ PartType::Campfire, { 0, 0, 4 }, 0 });
        gDone = plot->place({ PartType::Campfire, { 0, 0, 8 }, 0 });
        gFurnace = plot->place({ PartType::Furnace, { 0, 0, 12 }, 0 });
        if (!c.check("machines placed", gChest >= 0 && gHalf >= 0 && gDone >= 0 && gFurnace >= 0)) return true;
        int east = 0; // the chest's last cell towards +x
        while (plot->partAt({ east + 1, 0, 0 }) == gChest) ++east;
        ConduitRun run; run.material = "basic"; run.points = { { east * 8 + 6, 0, 4 }, { (east + 4) * 8, 0, 4 } };
        c.check("the belt added to the plot", plot->addBelt(run) > 0);
        // A chest and a tube into a macerator with no power: it takes what it buffers, the rest wait in the tube.
        const int tubeChest = plot->place({ PartType::Chest, { 0, 0, 16 }, 0 });
        const int sink = plot->place({ PartType::Macerator, { 8, 0, 16 }, 0 });
        int tubeEast = 0;
        while (plot->partAt({ tubeEast + 1, 0, 16 }) == tubeChest) ++tubeEast;
        ConduitRun tube; tube.kind = ConduitKind::Tube; tube.size = kTubeWidth; tube.material = kTubeMaterial;
        tube.points = { { tubeEast * 8 + 6, 0, 132 }, { 8 * 8, 0, 132 } };
        c.check("the tube added to the plot", tubeChest >= 0 && sink >= 0 && plot->addRun(tube) > 0);
        // A power net: a generator with one plank and a cable to a macerator with one ore; the fire it banks then stands.
        const int gen = plot->place({ PartType::Generator, { 0, 0, 20 }, 0 });
        int genEast = 0;
        while (plot->partAt({ genEast + 1, 0, 20 }) == gen) ++genEast;
        const int cable = plot->place({ PartType::Cable, { genEast + 1, 0, 20 }, 0 });
        const int powered = plot->place({ PartType::Macerator, { genEast + 2, 0, 20 }, 0 });
        c.check("generator, cable and macerator placed", gen >= 0 && cable >= 0 && powered >= 0);
        gGen = gen;
        // A millstone under a vertical shaft and a gearbox a hand crank drives (factory/rotation's one mill).
        gMill = plot->place(RotationPlot_PartAt(PartType::Millstone, { 1, 0, 24 }, 0));
        const int shaft = plot->place(RotationPlot_PartAt(PartType::Shaft, { 1, 2, 24 }, RotationPlot_OrientFor({ 0, 1, 0 })));
        const int box = plot->place(RotationPlot_PartAt(PartType::Gearbox, { 1, 3, 24 }, 0));
        const int crank = plot->place(RotationPlot_PartAt(PartType::HandCrank, { 0, 3, 24 }, RotationPlot_OrientFor({ 1, 0, 0 })));
        c.check("millstone, shaft, gearbox and crank placed", gMill >= 0 && shaft >= 0 && box >= 0 && crank >= 0);
        const int inHatch = PlaceLargeMacerator(*plot, { 24, 1, 24 }, gCtl);
        c.check("a large macerator formed", inHatch >= 0);
        // An MV miner with no power on ground over a deposit, in a plot of its own.
        Vector3 ore{};
        const DepositDrill* dd = Deposits_Drill(Deposits_All(), "miner");
        if (c.check("a deposit near the start", dd && GroundOverDeposit(c, dd->reach - 8.0f, ore)))
            c.check("a miner placed", c.body->plots->plotFor(ore, 0.0f, true)->place({ PartType::Miner, { 0, 0, 0 }, 0 }) >= 0);
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        Factory::Insert(c.body->id, gPlotId, tubeChest, "iron_ore", 200); // more than the macerator's buffer of 64
        Factory::InsertFuel(c.body->id, gPlotId, gen, "oak_planks", 1);
        Factory::Insert(c.body->id, gPlotId, powered, "iron_ore", 1);
        Factory::Insert(c.body->id, gPlotId, gMill, "stone", 8);
        Factory::Insert(c.body->id, gPlotId, inHatch, "iron_ore", 8);
        Factory::WaitTicks(2);
        Factory::Crank(c.body->id, gPlotId, crank); // once: it turns 6 ticks and stops, the millstone part way
        Factory::Insert(c.body->id, gPlotId, gChest, "iron_ingot", 40);
        // (fuel first: a log goes to an empty fuel slot, else to the input) fibre burns 100 of the log's 200 ticks
        Factory::Insert(c.body->id, gPlotId, gHalf, "fibre", 1);
        Factory::Insert(c.body->id, gPlotId, gHalf, "oak_log", 1);
        Factory::Insert(c.body->id, gPlotId, gDone, "oak_planks", 1);
        Factory::Insert(c.body->id, gPlotId, gDone, "oak_log", 1);
        Factory::Insert(c.body->id, gPlotId, gFurnace, "iron_ore", 5);
        Factory::SetPick(c.body->id, gPlotId, gFurnace, "iron_ingot");
        Factory::WaitTicks(400); // both campfires stop, the belt fills and sleeps
        const MachineView half = ViewOf(c.body->id, gHalf);
        c.check("a campfire stands half way through a craft", half.valid && half.progress > 0 && half.progress < half.duration,
                TextFormat("progress %d of %d", half.progress, half.duration));
        const MachineView done = ViewOf(c.body->id, gDone);
        c.check("the other campfire has made its charcoal", done.valid && done.output.find("charcoal") != std::string::npos, done.output);
        const MachineView furnace = ViewOf(c.body->id, gFurnace);
        c.check("the furnace holds its ore and pick", furnace.valid && furnace.input.find("iron_ore") != std::string::npos && furnace.pick == "iron_ingot",
                furnace.input + " / " + furnace.pick);
        Factory::BeltPlotView belts;
        c.check("items wait on the belt", Factory::BeltItems(c.body->id, gPlotId, belts) && !belts.lines.empty() && !belts.lines[0].pos.empty());
        const MachineView mill = ViewOf(c.body->id, gMill);
        c.check("the millstone stands part way", mill.valid && mill.progress > 0 && mill.progress < mill.duration,
                TextFormat("progress %d of %d", mill.progress, mill.duration));
        // A pit 12 m along the ground from the start.
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(dir, { 0.0f, 1.0f, 0.0f }));
        const Vector3 along = Vector3Normalize(Vector3Add(dir, Vector3Scale(side, 12.0f / c.field->radius)));
        const Vector3 dig = Vector3Scale(along, c.field->radius + c.field->elevation(along) - 0.5f);
        const TerrainEdit pit{ dig, 2.5f, -1.0f, true };
        ApplyTerrainEdits(*c.body, &pit, 1, EditCause::Test);
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        gBefore = c.regionChecksumLines();
        c.check("the table has lines", !gBefore.empty());
        gSavedBefore = SavedFactoryLines(c.body->id);
        // every kind of line and state this covers is there before the save: tube packets, a deposit, a claimed job, charge
        for (const std::string& l : gSavedBefore) c.note("saved: " + l.substr(0, 90));
        auto written = [](const std::string& start, const std::string& has) {
            return std::any_of(gSavedBefore.begin(), gSavedBefore.end(), [&](const std::string& l) { return l.rfind(start, 0) == 0 && l.find(has) != std::string::npos; });
        };
        const std::string genLine = "m " + std::to_string(gPlotId) + " " + std::to_string(gGen) + " -1 0 ";
        const std::string at = "m " + std::to_string(gPlotId) + " " + std::to_string(gCtl) + " ";
        c.check("items wait in the tube", written("t ", "iron_ore"));
        c.check("the miner's deposit is written", written("d ", ""));
        c.check("the large macerator holds a job", written(at, " mbjob "));
        c.check("the generator holds banked fire", written(genLine, "") && !written(genLine + "0 ", ""));
        Factory::WaitTicks(20);
        c.check("the machines stand still", c.regionChecksumLines() == gBefore && SavedFactoryLines(c.body->id) == gSavedBefore);
        c.dumpRegionChecksums("before");
        // (fluid_pond's pattern) save, go 300 m away so a reload cannot restore the player's spot, load.
        const bool saved = SaveWorld(c.world);
        if (!c.check("saved", saved)) return true;
        player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Scale(dir, c.field->radius + 300.0f)));
        const bool loaded = LoadWorldSave(c.world);
        c.check("loaded after moving away", loaded, LastLoadError());
        gLoadFrame = c.frame;
        return true;
    });
    s.step("reload: dump the table again, compare", 90.0, [](ScenarioCtx& c) {
        c.waitingFor("the world idle after the load");
        if (c.frame - gLoadFrame < 20) return false; // the layouts reach the factory, as saves/golden-load waits
        if (c.T < 1.0 || !WorldIdle()) return false;
        // No c.field here: the load rebuilt the world, so the field the build step cached is gone (#879).
        Factory::Sync(c.world);
        Factory::WaitTicks(5);
        const std::vector<std::string> after = c.regionChecksumLines();
        c.dumpRegionChecksums("after");
        // (#3699) Compare the sets with the factory line's body id as "<body>" on both sides; hashes exact.
        std::set<std::string> beforeSet, afterSet;
        for (const std::string& l : gBefore) beforeSet.insert(CompareLine(l));
        for (const std::string& l : after) afterSet.insert(CompareLine(l));
        std::string msg = std::to_string(gBefore.size()) + " lines before, " + std::to_string(after.size()) + " after";
        if (beforeSet != afterSet) {
            for (const std::string& l : beforeSet)
                if (!afterSet.count(l)) { msg += "; first line only before: " + l; break; }
        }
        c.check("the region table survives the save and reload", beforeSet == afterSet, msg);
        const std::vector<std::string> saved = SavedFactoryLines(c.body->id);
        std::string diff = std::to_string(gSavedBefore.size()) + " lines before, " + std::to_string(saved.size()) + " after";
        for (const std::string& l : gSavedBefore)
            if (std::find(saved.begin(), saved.end(), l) == saved.end()) { diff += "; first line only before: " + l; break; }
        c.check("the factory's save lines survive the save and reload", saved == gSavedBefore, diff);
        return true;
    });
}
