// world/rift-puzzle-view (#3859 slice 1): the outlines at a fallen rift end on Terra (seed 42), from the player's eye.
// The approach (9 outlines, the hint), the hover label on a post, a wrong block (red with crosses), then quartz carried
// (the hint goes), a filled arch waiting for its relics, and the repair (the outlines go).
// Capture: --scenario world/rift-puzzle-view --scenario-no-record with the recorder's own flags; the recording starts on cue.
#include "scenario.h"
#include "buildtool.h"
#include "inventory.h"
#include "player.h"
#include "plots.h"
#include "structures.h"
#include "world.h"
#include <raymath.h>

namespace {
struct State { bool any = false; Vector3 at{}, start{}; RiftArch arch; int wrongPart = -1; } S;
constexpr const char* kItems[] = { "ancient_relic", "relic_shard", "relic_dust", "quartz", "quartz_block", "amethyst", "amethyst_block", "glow_crystal" };

Plot* ArchPlot(const ScenarioCtx& c) { return c.body->plots && S.arch.plot ? c.body->plots->byId(S.arch.plot) : nullptr; }
Vector3 Ground(const ScenarioCtx& c, Vector3 near, float height) {
    const Vector3 d = Vector3Normalize(near);
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + height);
}
// The middle of a piece's cell, body-local.
Vector3 CellMiddle(const Plot& plot, const Part& p) {
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(p, fp);
    const Int3 c = fp.front().first;
    return plot.toBody({ (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + 0.5f) * kCellSize });
}
// The highest missing post: above a stump, open to the eye.
const Part* HighPost() {
    const Part* best = nullptr;
    for (const RiftPiece& rp : S.arch.pieces)
        if (rp.state == RiftCell::Missing && rp.part.type == PartType::Post && (!best || rp.part.origin.y > best->origin.y)) best = &rp.part;
    return best;
}
void LookAt(ScenarioCtx& c, Vector3 target) {
    player.forward = c.body->dirToWorld(Vector3Normalize(Vector3Subtract(target, c.body->toLocalD(player.lastEyeD).toFloat())));
}
// Where to look to see the whole arch: between its posts.
Vector3 ArchMiddle(const Plot& plot) {
    Vector3 sum{};
    for (const RiftPiece& rp : S.arch.pieces) sum = Vector3Add(sum, CellMiddle(plot, rp.part));
    return Vector3Scale(sum, 1.0f / (float)S.arch.pieces.size());
}
}

SCENARIO("world/rift-puzzle-view") {
    s.tags = { "visual", "structures" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day", "--record-on-cue" };
    s.timeout = 500.0;
    s.needsRender = true;

    s.step("flown to the first rift end", 300.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and the ground at the rift built");
        if (c.T < 1.0) return false;
        static bool flown = false;
        if (!flown) {
            flown = true;
            S.any = Structures_TestRiftEnd(*c.body, 0, S.at, S.start);
            if (!c.check("Terra has a rift end", S.any)) { c.fail("no rift end"); return true; }
        }
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(Vector3Normalize(S.at), { 0, 1, 0 }));
        c.camera(Ground(c, Vector3Add(S.at, Vector3Scale(side, 8.0f)), 2.0f), S.at, Vector3Normalize(S.at));
        return c.t > 2.0 && WorldIdle();
    });
    s.step("on foot in front of the fallen arch", 120.0, [](ScenarioCtx& c) {
        if (!S.any) return true;
        // The world builds sites only round a player on foot: set down beside the end, then in front of the arch.
        static bool down = false, put = false;
        if (!down) {
            down = true;
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(Vector3Normalize(S.at), { 0, 1, 0 }));
            player.flyMode = false;
            player.placeAt(c.world, *c.body, c.body->toWorld(Ground(c, Vector3Add(S.at, Vector3Scale(side, 8.0f)), 1.0f)));
            gScenarioInput = true;
            for (const char* item : kItems) inventory.remove(item, inventory.count(item));
        }
        if (!put) {
            Structures_RiftArch(*c.body, S.start, 0, S.arch);
            const Plot* plot = ArchPlot(c);
            c.waitingFor(TextFormat("the stumps built (skip '%s')", Structures_LastSkip()));
            if (!plot || Structures_JobsPending() > 0) return false;
            put = true;
            // The arch is thin along one of its plot's two level axes: stand off that face.
            Int3 lo{ 1 << 20, 0, 1 << 20 }, hi{ -(1 << 20), 0, -(1 << 20) };
            for (const RiftPiece& rp : S.arch.pieces) {
                lo.x = std::min(lo.x, rp.part.origin.x); hi.x = std::max(hi.x, rp.part.origin.x);
                lo.z = std::min(lo.z, rp.part.origin.z); hi.z = std::max(hi.z, rp.part.origin.z);
            }
            const Vector3 face = hi.x - lo.x >= hi.z - lo.z ? plot->north : plot->east;
            player.placeAt(c.world, *c.body, c.body->toWorld(Ground(c, Vector3Add(ArchMiddle(*plot), Vector3Scale(face, 5.0f)), 1.0f)));
        }
        LookAt(c, ArchMiddle(*ArchPlot(c)));
        c.waitingFor(TextFormat("the player at rest (grounded %d)", player.grounded ? 1 : 0));
        return c.t > 2.0 && player.grounded && WorldIdle();
    });
    s.step("approach: the outlines and the hint", 20.0, [](ScenarioCtx& c) {
        if (!S.any) return true;
        LookAt(c, ArchMiddle(*ArchPlot(c)));
        static bool cued = false;
        if (!cued) { cued = true; c.cue(); }
        if (c.t < 3.0) return false;
        const RiftOutlineStats st = BuildTool_TestRiftOutlines();
        c.eq("arches outlined", st.arches, 1);
        c.eq("cells missing", st.missing, 9);
        c.eq("cells wrong", st.wrong, 0);
        c.check("the hint shows with no blocks", st.hint);
        return true;
    });
    s.step("hover names the material", 20.0, [](ScenarioCtx& c) {
        if (!S.any) return true;
        const Part* post = HighPost();
        if (!post) { c.check("a post is missing", false); return true; }
        LookAt(c, CellMiddle(*ArchPlot(c), *post));
        if (c.t < 3.0) return false;
        const std::string hover = BuildTool_TestRiftOutlines().hover;
        c.check("the label names the post's material", hover.find("Post: ") == 0 && hover.find("uartz") != std::string::npos, hover);
        return true;
    });
    s.step("a wrong block shows as wrong", 20.0, [](ScenarioCtx& c) {
        if (!S.any) return true;
        Plot* plot = ArchPlot(c);
        const Part* post = HighPost();
        if (S.wrongPart < 0) {
            if (!post) { c.check("a post is missing", false); return true; }
            Part wrong{ PartType::Cube, post->origin, 0, (uint8_t)BuildMaterialForItem("stone_brick") };
            S.wrongPart = plot->place(wrong);
            if (!c.check("the wrong block is placed", S.wrongPart >= 0)) return true;
        }
        LookAt(c, CellMiddle(*plot, plot->parts[S.wrongPart]));
        if (c.t < 3.0) return false;
        const RiftOutlineStats st = BuildTool_TestRiftOutlines();
        c.eq("cells wrong", st.wrong, 1);
        c.eq("cells missing", st.missing, 8);
        return true;
    });
    s.step("quartz carried: no hint", 10.0, [](ScenarioCtx& c) {
        if (!S.any) return true;
        static bool given = false;
        if (!given) {
            given = true;
            ArchPlot(c)->remove(S.wrongPart);
            inventory.add("quartz", 28);
            inventory.add("amethyst_block", 2);
        }
        LookAt(c, ArchMiddle(*ArchPlot(c)));
        if (c.t < 1.0) return false;
        const RiftOutlineStats st = BuildTool_TestRiftOutlines();
        c.check("no hint with the materials carried", !st.hint);
        c.eq("cells missing again", st.missing, 9);
        return true;
    });
    s.step("filled, no relics: the arch names them", 20.0, [](ScenarioCtx& c) {
        if (!S.any) return true;
        static bool filled = false;
        if (!filled) { filled = true; c.eq("pieces filled", Structures_TestFillRift(*c.body, S.start, 0), 9); }
        LookAt(c, ArchMiddle(*ArchPlot(c)));
        if (c.t < 3.0) return false;
        const std::string whole = BuildTool_TestRiftOutlines().whole;
        c.check("the line names the relics", whole.find("relic") != std::string::npos, whole);
        return true;
    });
    s.step("repaired: no outlines", 30.0, [](ScenarioCtx& c) {
        if (!S.any) return true;
        static bool asked = false;
        if (!asked) {
            asked = true;
            for (const char* item : { "ancient_relic", "relic_shard", "relic_dust" }) inventory.add(item, 64);
            Structures_TestFillRift(*c.body, S.start, 0);
            c.check("repaired", Structures_RepairRift(*c.body, *c.field, S.start, 0, inventory) == RiftRepairResult::Repaired);
        }
        LookAt(c, ArchMiddle(*ArchPlot(c)));
        if (c.t < 3.0 || Structures_JobsPending() > 0) return false;
        c.eq("arches outlined", BuildTool_TestRiftOutlines().arches, 0);
        return true;
    });
}
