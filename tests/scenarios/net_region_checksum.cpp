// net/region-checksum-reload (#3699): the per-region checksum table survives a save and a reload unchanged. Build a
// small world, dump the table ("before"), save, move the player 300 m away, load, dump ("after"): every line must be
// the same. So must the lines Factory::Save writes for the body (they also hold what StateHash leaves out: a machine's
// recipe pick, a campfire's fire). The world's machines hold state that stands still while ticks run, so the two sides
// compare exactly: a campfire out of fuel half way through a craft, one done with fuel ticks left, an unpowered furnace
// with ore and a picked recipe, and a chest feeding a belt that leads nowhere. No server, no wire, no save-format change.
#include "scenario.h"
#include "factory.h"
#include "plots.h"
#include "player.h"
#include "world.h"
#include <algorithm>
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
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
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
        c.check("the factory wrote its machines and belt", gSavedBefore.size() >= 6, TextFormat("%d lines", (int)gSavedBefore.size()));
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
