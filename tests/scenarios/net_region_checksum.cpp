// net/region-checksum-reload (#3699): the per-region checksum table survives a save and a reload unchanged. Build a
// small world, dump the table ("before"), save, move the player 300 m away, load, dump ("after"): every line must be
// the same. No server, no wire, no save-format change.
#include "scenario.h"
#include "factory.h"
#include "plots.h"
#include "player.h"
#include "world.h"
#include <memory>
#include <set>
#include <string>
#include <vector>

namespace {
std::vector<std::string> gBefore; // the table before the save, as dump lines
uint32_t gPlotId = 0;             // the plot the chest sits in
int gChest = -1;                  // the chest's part index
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
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        Factory::Insert(c.body->id, gPlotId, gChest, "iron_ingot", 40);
        Factory::WaitTicks(5);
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
        return true;
    });
}
