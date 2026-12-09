// terrain/edit-log (#3343, step 1): every resolved terrain edit is one numbered record in the body's edit log, in resolve
// order, with its cause; the snapshot's stroke counter is unchanged by the log. In the sandbox: one stroke, a 100-stroke
// batch, an async fold published, and a region install (Region_Encode of the edited region, installed again).
#include "scenario.h"
#include "world.h"
#include <raymath.h>
#include <memory>
#include <string>
#include <vector>

namespace {
std::shared_ptr<TerrainFold> fold;
EditCursor cursor;
size_t strokesBefore = 0;
std::vector<EditRecord> seen;
void Drain(Planetoid& p) { p.editLog.read(cursor, [](const EditRecord& r) { seen.push_back(r); return true; }); }
}

SCENARIO("terrain/edit-log") {
    s.tags = { "terrain" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.step("edits: one stroke, a 100-stroke batch, an async fold", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Planetoid& p = *c.body;
        const Vector3 d = Vector3Normalize(c.spawnDirLocal());
        const Vector3 ground = Vector3Scale(d, c.field->radius + c.field->elevation(d));
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(d, { 0, 1, 0 }));
        if (!c.check("nothing logged before the first edit", World_EditRevision(p) == 0)) return true;
        cursor = p.editLog.head();
        strokesBefore = p.edits->strokes;

        ApplyTerrainEdit(p, { ground, 1.5f, -1.0f, true }, EditCause::Player);
        std::vector<TerrainEdit> batch;
        for (int i = 0; i < 100; ++i) batch.push_back({ Vector3Add(ground, Vector3Scale(side, 0.5f * (float)i)), 1.0f, -1.0f, true });
        ApplyTerrainEdits(p, batch.data(), batch.size(), EditCause::Structure);
        std::vector<TerrainEdit> async;
        for (int i = 0; i < 7; ++i) async.push_back({ Vector3Add(ground, Vector3Scale(side, -3.0f - (float)i)), 1.0f, -1.0f, true });
        fold = FoldTerrainEditsAsync(p, async, EditCause::Crater);
        return true;
    });
    s.step("publish the fold, then check the records", 30.0, [](ScenarioCtx& c) {
        Planetoid& p = *c.body;
        c.waitingFor("the async fold");
        if (!fold->done.load()) return false;
        if (!c.check("the fold published", PublishTerrainFold(p, *fold))) return true;
        c.check("revision 3 after three resolved edits", World_EditRevision(p) == 3);
        Drain(p);
        if (!c.check("a cursor from before read three records, once", seen.size() == 3)) return true;
        Drain(p);
        c.check("a second read delivers nothing", seen.size() == 3);
        c.check("numbered 1, 2, 3", seen[0].revision == 1 && seen[1].revision == 2 && seen[2].revision == 3);
        c.check("strokes 1, 100, 7", seen[0].strokes == 1 && seen[1].strokes == 100 && seen[2].strokes == 7);
        c.check("causes player, structure, crater", seen[0].cause == EditCause::Player && seen[1].cause == EditCause::Structure && seen[2].cause == EditCause::Crater);
        c.check("each record names the chunks it touched", !seen[0].chunks.empty() && !seen[1].chunks.empty() && !seen[2].chunks.empty());
        c.check("the snapshot's stroke counter is the sum (the log did not change it)", p.edits->strokes == strokesBefore + 108);

        const std::vector<TerrainDeltas::Key> regions = Regions_List(*p.edits);
        if (!c.check("an edited region exists", !regions.empty())) return true;
        const std::vector<uint8_t> bytes = Region_Encode(*p.edits, regions[0]);
        c.check("the region installs", Region_Install(p, regions[0], bytes.data(), bytes.size()));
        Drain(p);
        c.check("the install is record 4, cause region-install", seen.size() == 4 && seen[3].revision == 4 && seen[3].cause == EditCause::RegionInstall);
        return true;
    });
}
