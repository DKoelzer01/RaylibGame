#include "profiler.h"
#include "machinemodels.h"
#include "machinetiers.h"
#include "machineact.h"
#include "buildtool.h"
#include "settlementrooms.h"
#include "belttool.h"
#include "translucent.h"
#include "researchgate.h"
#include "playerinput.h"
#include "waterworks.h"
#include "survival.h"
#include "farming.h"
#include "audio.h"
#include "spacesounds.h"
#include "gamerng.h"
#include "events.h" // (#4308) Events_MeteoriteLoot
#include "gameui.h"
#include "hotbar.h"
#include "inventory.h"
#include "player.h"
#include "terraintool.h"
#include "world.h"
#include "worldtypes.h"
#include "simclock.h"
#include "factory.h"
#include "rotationsources.h"
#include "alchemy.h" // (#1254) phials on vessels, the run on their panel
#include "structures.h" // (#1641 slice 2c) breakable props
#include "ship.h"       // (#3859) no rift outlines from the pilot seat
#include "blueprint.h"
#include <deque>
#include "claims.h"
#include "playerrecord.h"
#include "tome.h"
#include "menus.h"
#include "net.h"
#include "netclient.h" // (#3859) rift requests of a joined client
#include "hostserver.h" // (#1684) Host_BroadcastPartEdits
#include "ruincache.h"  // (#2072)
#include "teamstore.h"  // (#2072) a joined client's team: its alternate recipes
#include "navigation.h" // (#2072) Nav_MinimapRect: the cache panel keeps clear of the minimap
#include "combat.h"     // (#2072) Combat_Drop: a cache's overflow
#include "skills.h"     // (#3352) Skills_CombatLevel: the gear roll
#include "playersession.h"
#include "shapepicker.h" // (#3406) the wheel cycles Favourites + Recent
#include "multiblock.h" // (#1429 PR 3)
#include "composed.h"   // (#1613) the smith's hammer an anvil needs
#include "forge.h"
#include "forgehud.h"
#include "rotation.h" // (#5966) SlowHint, kAlternator
#include "forgeplay.h" // (#1613 slice 3)
#include "toolwear.h"
#include "foci.h"  // (#2596) Foci_Find
#include "magic.h" // (#2596) Magic_Enabled
#include "magicmachines.h"
#include "contraption.h" // (#3839 C1) Contraption_Assemble / Contraption_Disassemble / Contraption_All

bool BuildTool_IsHammer(const std::string& held) { // (#1613) a smith's hammer, worn out or not (a worn one still strikes, to say so)
    return held == "tool_hammer" || Composed_HammerTier(held, ToolWear_HeldData(held)) > 0;
}

AnvilRmb BuildTool_AnvilRmb(uint64_t body, uint32_t plot, int part, const std::string& held) {
    if (!held.empty()) { // one of it on the anvil
        if (!Factory::Accepts(PartType::Anvil, held)) return AnvilRmb::Refused;
        if (!inventory.remove(held, 1)) return AnvilRmb::Nothing;
        MachineAct_Insert(body, plot, part, held, 1);
        return AnvilRmb::Put;
    }
    // Empty-handed: the finished piece if there is one, else the last piece put on (the machine screen's view of it).
    const MachineView v = Factory::View(body, plot, part);
    const bool done = std::any_of(v.outSlots.begin(), v.outSlots.end(), [](const auto& s) { return !s.first.empty(); });
    int slot = -1;
    for (int i = 0; i < (int)v.inSlots.size(); ++i) if (!v.inSlots[i].first.empty()) slot = i;
    if (done) MachineAct_Extract(body, plot, part);
    else if (slot >= 0) MachineAct_TakeSlot(body, plot, part, slot, 0);
    else return AnvilRmb::Nothing;
    return AnvilRmb::Took;
}

namespace {
// The hammer gate of a strike or a stroke: a smith's hammer in hand of the job's metal tier or better; *wears: the hammer wears for it
// (not creative, and a job on the anvil).
AnvilStrike AnvilHammerGate(uint64_t body, uint32_t plot, int part, bool* wears) {
    const std::string job = Factory::AnvilJobItem(body, plot, part);
    *wears = !terrainTool.creative && !job.empty();
    if (!*wears) return AnvilStrike::Ok;
    return Composed_AnvilStrike(terrainTool.heldTool, ToolWear_HeldData(terrainTool.heldTool), Forge_JobTier(job));
}
}

AnvilStrike BuildTool_StrikeAnvil(uint64_t body, uint32_t plot, int part) {
    // (#1613) A smith's hammer in hand of the job's metal tier or better; every strike on work wears it. Creative: free.
    bool wears = false;
    const AnvilStrike ok = AnvilHammerGate(body, plot, part, &wears);
    if (ok != AnvilStrike::Ok) return ok;
    if (wears) { // (#1613 slice 3) the Quick forge is a fixed number of strokes' wear
        ToolWear_OnStroke(terrainTool.heldTool, Factory::QuickForge(body, plot, part) ? kQuickForgeWear : 1);
    }
    if (gForgeRequest && Factory::Remote()) { gForgeRequest(body, plot, part, 5, 0, 0, 0, 0, 0); return AnvilStrike::Ok; } // (#1613 slice 4) joined: the host strikes, at our Smithing level
    Factory::Strike(body, plot, part);
    return AnvilStrike::Ok;
}

AnvilStrike BuildTool_StrokeAnvil(uint64_t body, uint32_t plot, int part, const ForgeMove& mv, bool* played) {
    bool wears = false;
    *played = false;
    const AnvilStrike ok = AnvilHammerGate(body, plot, part, &wears);
    if (ok != AnvilStrike::Ok) return ok;
    if (gForgeRequest && Factory::Remote()) { // (#1613 slice 4) joined: the host replays the stroke (the session we last heard of must exist); the hammer wears here as ever
        Factory::ForgeSessionView sv;
        if (!Factory::ForgeSession(body, plot, part, sv) || sv.finished) return AnvilStrike::Ok;
        gForgeRequest(body, plot, part, 1, (int)mv.type, mv.x, mv.y, mv.dx, mv.dy);
        if (wears) ToolWear_OnStroke(terrainTool.heldTool, 1);
        *played = true;
        return AnvilStrike::Ok;
    }
    if (!Factory::ForgeStroke(body, plot, part, mv)) return AnvilStrike::Ok; // no session, or the stroke queue is full: nothing struck
    if (wears) ToolWear_OnStroke(terrainTool.heldTool, 1);
    *played = true;
    return AnvilStrike::Ok;
}
#include <ctime>

#include "uipalette.h"

#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <cmath>
#include <map>
#include <set>

// (buildTool: the local PlayerSession's, src/space/playersession.cpp, #313)

namespace {
    // The current aim: a placement (plot may be null = a new plot at newOrigin) and/or a part to remove.
    struct Aim {
        Planetoid* body = nullptr;
        Plot* plot = nullptr;           // existing plot to place into (null: start a new one)
        Vector3 newOrigin{};            // body-local, for a new plot
        Vector3 facing{};
        Part part{};
        bool canPlace = false;
        Plot* removePlot = nullptr;
        int removePart = -1;
        bool isFree = false;            // (#3289) the placement takes `free`
        FreeXform free{};
    } aim;
    DecorHold decorHold;            // (#3289) see DecorHold

    // A throwaway plot frame for previewing a new plot's first part.
    Plot preview;

    float viewYaw = 0.0f;                      // (#1771) R/V turns the next new plot's frame about up
    constexpr float kPlotYawStep = 0.2617994f; // 15 degrees in rad
    // (#1771) ld (body-local view dir) on the tangent plane at up, turned about up by viewYaw;
    // empty when the view is near-vertical (createAt keeps the cardinal frame).
    Vector3 ViewFacing(const Vector3& ld, const Vector3& up) {
        const Vector3 fwd = Vector3Subtract(ld, Vector3Scale(up, Vector3DotProduct(ld, up)));
        if (Vector3Length(fwd) < 0.1f) return {};
        const Vector3 f = Vector3Normalize(fwd);
        return Vector3Normalize(Vector3Add(Vector3Scale(f, cosf(viewYaw)), Vector3Scale(Vector3CrossProduct(up, f), sinf(viewYaw))));
    }
    // (#1771) The frame PlotSet::createAt builds from a facing (plots.cpp:1890-1899).
    void PlotFrameFor(const Vector3& up, const Vector3& facing, Vector3& east, Vector3& north) {
        const Vector3 fwd = Vector3Subtract(facing, Vector3Scale(up, Vector3DotProduct(facing, up)));
        if (Vector3Length(fwd) >= 0.1f) east = Vector3Normalize(Vector3CrossProduct(fwd, up));
        else {
            east = Vector3CrossProduct({ 0, 1, 0 }, up);
            if (Vector3Length(east) < 0.1f) east = { 1, 0, 0 };
            east = Vector3Normalize(east);
        }
        north = Vector3CrossProduct(up, east);
    }

    Vector3 PlotDir(const Plot& p, Int3 v) {
        return Vector3Add(Vector3Add(Vector3Scale(p.east, (float)v.x), Vector3Scale(p.up, (float)v.y)), Vector3Scale(p.north, (float)v.z));
    }
}

bool IsMachineItem(const std::string& id) {
    for (int t = 0; t < (int)PartType::Count; ++t) if (id == PartCostItem((PartType)t) && IsMachine((PartType)t)) return true;
    { PartType vt; int vs = 0; if (MachineTiers_ItemPart(id, vt, vs)) return true; } // (#1427 L7a) a tiered variant
    return id == "steel_anvil" || id == "tungsten_steel_anvil"; // (#5043)
}

// Foundation (#210): the terrain inside the part's cells is subtracted, exactly those boxes (a carve, as mining, but with
// no yield), and nothing else changes: no fill under it, no brush reaching past it (the plot carries parts above ground).
namespace {
    bool foundationBatching = false;            // (#1167) between Begin and EndFoundationBatch
    std::vector<TerrainEdit> foundationBatch;
    // (#1183) A blueprint's foundations land over the next frames: the edits wait here (with their body) and each frame
    // applies them in small groups until kFoundationFrameMs is spent; the parts are placed at once. (The terrain edit was
    // ~11.7 of a 60-part placement's ~11.8 ms in one frame.) RAYLIBGAME_BLUEPRINT_ASYNC=0: all in the placing frame (A/B).
    struct PendingFoundation { uint64_t body; TerrainEdit edit; };
    std::deque<PendingFoundation> foundationsPending;
    // A frame's share for foundations (#1372, perf/blueprint-place with the world idle, 2026-11-21): a 60-part placement all in
    // one frame was a ~12 ms frame; queued at 3 ms its worst frame after was +5.4 ms over a ~2.7 ms baseline (5 frames), at
    // 1 ms +3.9 ms (14 frames, ~0.23 s). An edit costs ~0.16 ms. RAYLIBGAME_FOUNDATION_MS overrides (A/B).
    const double kFoundationFrameMs = [] { const char* e = getenv("RAYLIBGAME_FOUNDATION_MS"); return e ? atof(e) : 1.0; }();
    constexpr size_t kFoundationGroup = 4;      // edits applied together (one snapshot each); 2 measured no better (#1183)
}
void BuildTool_BeginFoundationBatch(bool always) { // RAYLIBGAME_BLUEPRINT_BATCH=0: a batch per part, as before (A/B)
    static const bool on = !(getenv("RAYLIBGAME_BLUEPRINT_BATCH") && getenv("RAYLIBGAME_BLUEPRINT_BATCH")[0] == '0');
    foundationBatching = on || always; foundationBatch.clear();
}
void BuildTool_EndFoundationBatch(Planetoid& body) {
    PROFILE_SCOPE("blueprint foundations");
    foundationBatching = false;
    static const bool async = !(getenv("RAYLIBGAME_BLUEPRINT_ASYNC") && getenv("RAYLIBGAME_BLUEPRINT_ASYNC")[0] == '0');
    if (async) for (const TerrainEdit& e : foundationBatch) foundationsPending.push_back({ body.id, e });
    else if (!foundationBatch.empty()) ApplyTerrainEdits(body, foundationBatch.data(), foundationBatch.size(), EditCause::Structure);
    foundationBatch.clear();
}
void BuildTool_TakeFoundationBatch(std::vector<TerrainEdit>& out) {
    foundationBatching = false;
    out.insert(out.end(), foundationBatch.begin(), foundationBatch.end());
    foundationBatch.clear();
}
int BuildTool_PendingFoundations() { return (int)foundationsPending.size(); }
void BuildTool_ApplyPendingFoundations(double budgetMs) {
    if (foundationsPending.empty()) return;
    PROFILE_SCOPE("blueprint foundations (queued)");
    const double t0 = GetTime();
    // (#1372) the next group only if it fits the budget by the groups' cost so far (checking only before each group overran a
    // 3 ms budget to 4); at least one group a frame, so the queue always drains
    static double groupMs = 0.0; // a running average
    std::vector<TerrainEdit> group;
    int groups = 0;
    while (!foundationsPending.empty()) {
        const double spent = (GetTime() - t0) * 1000.0;
        if (budgetMs > 0.0 && groups > 0 && spent + groupMs > budgetMs) break;
        const uint64_t id = foundationsPending.front().body;
        group.clear();
        while (!foundationsPending.empty() && foundationsPending.front().body == id && group.size() < kFoundationGroup) { group.push_back(foundationsPending.front().edit); foundationsPending.pop_front(); }
        const double g0 = GetTime();
        if (Planetoid* b = Planetoid::find(id)) ApplyTerrainEdits(*b, group.data(), group.size(), EditCause::Structure); // (a body gone: its edits with it)
        const double ms = (GetTime() - g0) * 1000.0;
        groupMs = groupMs > 0.0 ? groupMs * 0.8 + ms * 0.2 : ms;
        ++groups;
    }
}

void BuildTool_LayFoundation(Planetoid& body, Plot& plot, const Part& part) {
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(part, fp);
    // The plot's axes in body-local space.
    const Vector3 o = plot.toBody({ 0, 0, 0 });
    const Vector3 ax = Vector3Normalize(Vector3Subtract(plot.toBody({ 1, 0, 0 }), o));
    const Vector3 ay = Vector3Normalize(Vector3Subtract(plot.toBody({ 0, 1, 0 }), o));
    const Vector3 az = Vector3Normalize(Vector3Subtract(plot.toBody({ 0, 0, 1 }), o));
    const float h = 0.5f * kCellSize;
    std::vector<TerrainEdit> edits;
    for (const auto& c : fp) {
        const Vector3 centre = plot.toBody({ (c.first.x + 0.5f) * kCellSize, (c.first.y + 0.5f) * kCellSize, (c.first.z + 0.5f) * kCellSize });
        // Anything solid in the cell? (its centre and corners)
        bool solid = body.densityAt(centre) >= ISO_LEVEL;
        for (int k = 0; k < 8 && !solid; ++k) {
            const Vector3 corner = Vector3Add(centre, Vector3Add(Vector3Scale(ax, (k & 1) ? h * 0.95f : -h * 0.95f),
                                   Vector3Add(Vector3Scale(ay, (k & 2) ? h * 0.95f : -h * 0.95f), Vector3Scale(az, (k & 4) ? h * 0.95f : -h * 0.95f))));
            solid = body.densityAt(corner) >= ISO_LEVEL;
        }
        if (!solid) continue;
        TerrainEdit e{};
        e.center = centre;
        e.carve = true;
        e.box = true;
        e.half = { h, h, h };
        e.ax = ax; e.ay = ay; e.az = az;
        e.radius = h * 1.7320508f; // its bounding reach (dirty chunks, trees, fluid)
        edits.push_back(e);
    }
    if (foundationBatching) { foundationBatch.insert(foundationBatch.end(), edits.begin(), edits.end()); return; } // (#1167)
    if (!edits.empty()) ApplyTerrainEdits(body, edits.data(), edits.size(), EditCause::Structure);
}

BuildToolNetEdit gBuildToolNetEdit;
std::function<void(Planetoid& body, Plot& plot, int partIndex)> gFormRequest;

// (#1429 PR 3) "Large tank formed": the toast for a controller going formed or unformed. An unformed controller that was
// broken itself says nothing (it is gone).
static void ToastFormed(const Plot& plot, int partIndex, bool formed) {
    if (partIndex < 0 || partIndex >= (int)plot.parts.size()) return;
    const MbDef* d = Multiblock_DefForController(plot.parts[partIndex]);
    if (!d) return;
    GameUI_Toast(TextFormat("%s %s", d->name.c_str(), formed ? "formed" : "unformed"));
}

void BuildTool_NoteFormed(const Planetoid& body, const Plot& plot, int partIndex, bool formed) {
    if (partIndex < 0 || partIndex >= (int)plot.parts.size() || player.nearest != &body) return;
    const Int3 o = plot.parts[partIndex].origin;
    const Vector3 at = plot.toBody({ (o.x + 0.5f) * kCellSize, (o.y + 0.5f) * kCellSize, (o.z + 0.5f) * kCellSize });
    if (Vector3Distance(at, body.toLocalD(player.position).toFloat()) > 48.0f) return; // a structure out of sight: no toast
    ToastFormed(plot, partIndex, formed);
}

// After a part was placed or broken in this process's own world (solo, or a host's own player): the structures that no longer
// validate unform; a host tells its clients (a joined client's server does this, in the order of its edits).
static void RecheckLocal(Planetoid& body, Plot& plot) {
    if (plot.formed.empty()) return;
    for (int idx : Multiblock_Recheck(plot)) {
        ToastFormed(plot, idx, false);
        if (gNetRole == NetRole::Host) Host_BroadcastForm(body, plot, idx, false);
    }
}

// The wrench on a controller, in this process's own world (solo, or a host's own player).
static void FormLocally(Planetoid& body, Plot& plot, int partIndex) {
    const MbResult r = Multiblock_CheckController(plot, partIndex);
    if (!r.formed) { GameUI_Toast(TextFormat("Can't form: %s", r.problem.c_str())); Audio_Play(Sfx::Error, 0.5f); return; }
    Multiblock_SetFormed(plot, partIndex, true);
    ToastFormed(plot, partIndex, true);
    Audio_Play(Sfx::Build, 0.5f, 1.2f);
    if (gNetRole == NetRole::Host) Host_BroadcastForm(body, plot, partIndex, true);
}

// (#1429 PR 5) The structure ghost: each player's own view, no server state. A controller's ghost shows while a wrench is
// held after aiming at it, or stays on after E on the controller (E again hides it). Kept by the controller's cell, so a
// ghost survives the list of parts changing; one whose controller is gone is dropped.
namespace {
struct StructureGhost {
    uint64_t body = 0; uint32_t plot = 0; Int3 cell{ 0, 0, 0 };
    bool operator==(const StructureGhost& o) const { return body == o.body && plot == o.plot && cell == o.cell; }
};
std::vector<StructureGhost> ghostsOn;
StructureGhost wrenchGhost;
bool wrenchGhostOn = false;

// The controller part at a ghost's cell, or -1 (with its plot and body).
int GhostController(const StructureGhost& g, Planetoid*& body, Plot*& plot) {
    body = Planetoid::find(g.body);
    plot = body && body->plots ? body->plots->byId(g.plot) : nullptr;
    if (!plot) return -1;
    const int i = plot->partAt(g.cell);
    return i >= 0 && plot->parts[i].type == PartType::MbController ? i : -1;
}

// Items that other items in `need` are made from (a hatch from a casing) go last, so "Craft missing" crafts the hatch from a
// casing already carried before counting the casings still to make (GameUI_QueueToHold plans in order).
std::vector<std::pair<std::string, int>> CraftOrder(const std::map<std::string, int>& need) {
    const auto& recipes = itemDB.recipes();
    std::set<std::string> ingredient;
    for (const Recipe& r : recipes)
        if (need.count(r.output)) for (const auto& in : r.inputs) if (need.count(in.first) && in.first != r.output) ingredient.insert(in.first);
    std::vector<std::pair<std::string, int>> out;
    for (int pass = 0; pass < 2; ++pass)
        for (const auto& kv : need) if ((ingredient.count(kv.first) != 0) == (pass == 1)) out.push_back(kv);
    return out;
}

void CraftMissing(const std::map<std::string, int>& need) {
    if (need.empty()) { GameUI_Toast("Nothing missing: wrench + RMB on the controller forms it"); return; }
    const int before = GameUI_CraftQueueLength();
    const std::vector<std::string> failed = GameUI_QueueToHold(CraftOrder(need));
    std::string names;
    for (const std::string& id : failed) {
        const ItemDef* d = itemDB.find(id);
        names += (names.empty() ? "" : ", ") + (d ? d->name : id);
    }
    const bool queued = GameUI_CraftQueueLength() > before || failed.size() < need.size();
    if (!failed.empty()) { GameUI_Toast(TextFormat("Can't craft %s: missing materials or recipe", names.c_str())); Audio_Play(Sfx::Error, 0.5f); }
    else GameUI_Toast(queued ? "Crafting the missing parts" : "You carry every part: build them into the ghost");
}

// Each shown structure's cells still to build: a part's ghost where one is missing (the layer to build next brighter, the
// rest faint, so a tall structure builds bottom-up without clutter), red with crosses where a part is wrong or in the way.
void DrawStructureGhosts(Scene& world) {
    std::vector<StructureGhost> shown = ghostsOn;
    if (wrenchGhostOn && std::find(shown.begin(), shown.end(), wrenchGhost) == shown.end()) shown.push_back(wrenchGhost);
    std::vector<std::vector<Vector3>> faces;
    CellShapeFaces(CellShape{}, faces); // a full cube, in cell units
    for (const StructureGhost& g : shown) {
        Planetoid* body = nullptr; Plot* plot = nullptr;
        const int ctl = GhostController(g, body, plot);
        if (ctl < 0 || body != player.nearest) continue;
        const MbDef* def = nullptr;
        const MbResult r = Multiblock_CheckController(*plot, ctl, &def, true);
        if (!def || (r.nextLayer < 0 && r.grow.empty())) continue; // every cell right, and no optional segment to add
        const MbPlan plan = Multiblock_Plan(*def, Multiblock_All(), r);
        // (#2581) The cells to draw, then drawn in the translucent queue with the glass (a large tank's ghost sits among its
        // glass layers): one item per structure; RAYLIBGAME_TRANSLUCENT=0 draws them here as before.
        struct GhostBox { Vector3 lo; float scale; Color fill, edge; bool bad, linesOnly; };
        std::vector<GhostBox> boxes;
        for (size_t i = 0; i < r.cells.size(); ++i) {
            const MbCellResult& c = r.cells[i];
            if (c.status == MbCell::Ok) continue;
            const bool next = c.layer == r.nextLayer;
            const bool bad = c.status != MbCell::Missing;
            const ItemDef* item = plan.part[i].empty() ? nullptr : itemDB.find(plan.part[i]);
            const Color tint = bad ? Ui().bad : item ? item->color : Ui().good;
            const Color fill = Fade(tint, bad ? 0.30f : next ? 0.32f : 0.05f), edge = Fade(tint, bad || next ? 0.95f : 0.25f);
            // Shrunk 4 cm each side when missing (it reads as "goes here"), grown 2 cm when wrong (it stands off the part there).
            const float scale = bad ? 1.0f + 0.04f / kCellSize : 1.0f - 0.08f / kCellSize;
            boxes.push_back({ { (float)c.world.x, (float)c.world.y, (float)c.world.z }, scale, fill, edge, bad, false });
        }
        // (#2224) The next optional segment, once every cell is right: edges only, faint, in the part's colour (a cell to clear
        // or rebuild where the top is now reads the same: the whole outline is "the structure one repeat taller").
        for (const MbCellResult& c : r.grow) {
            const MbLegend* l = def->key(c.key);
            if (!l || l->role == MbRole::Air) continue; // air to clear: the parts around it outline the shape
            const ItemDef* item = (l->role == MbRole::Casing || l->role == MbRole::Part) ? itemDB.find(l->id) : nullptr;
            const Color edge = Fade(item ? item->color : Ui().good, 0.35f);
            const float scale = 1.0f - 0.16f / kCellSize; // 8 cm in each side: inside a part still standing there
            boxes.push_back({ { (float)c.world.x, (float)c.world.y, (float)c.world.z }, scale, BLANK, edge, false, true });
        }
        if (boxes.empty()) continue;
        const Matrix model = plot->cellModel(*body, world.renderOrigin);
        const bool queued = Translucent_Enabled();
        const Vector3 lo0 = boxes.front().lo; // (sorted by the structure's first cell)
        auto draw = [model, boxes = std::move(boxes), faces, queued]() {
            const bool lines = !queued || Translucent_FrontPass(); // (unculled: once, in the front pass)
            auto pm = [queued](Color c) { return queued ? Color{ (unsigned char)(c.r * c.a / 255), (unsigned char)(c.g * c.a / 255), (unsigned char)(c.b * c.a / 255), c.a } : c; };
            rlDrawRenderBatchActive();
            rlPushMatrix();
            rlMultMatrixf(MatrixToFloat(model));
            if (!queued) { rlDisableBackfaceCulling(); rlDisableDepthMask(); }
            for (const GhostBox& b : boxes) {
                auto toPlot = [&](Vector3 v) {
                    const Vector3 s = Vector3Add(Vector3Scale(Vector3Subtract(v, { 0.5f, 0.5f, 0.5f }), b.scale), { 0.5f, 0.5f, 0.5f });
                    return Vector3Scale(Vector3Add(b.lo, s), kCellSize);
                };
                const Color fill = pm(b.fill), edge = pm(b.edge);
                for (const auto& poly : faces) {
                    if (!b.linesOnly) for (size_t k = 1; k + 1 < poly.size(); ++k) DrawTriangle3D(toPlot(poly[0]), toPlot(poly[k]), toPlot(poly[k + 1]), fill);
                    if (!lines) continue;
                    for (size_t k = 0; k < poly.size(); ++k) DrawLine3D(toPlot(poly[k]), toPlot(poly[(k + 1) % poly.size()]), edge);
                    if (b.bad && poly.size() == 4) { DrawLine3D(toPlot(poly[0]), toPlot(poly[2]), edge); DrawLine3D(toPlot(poly[1]), toPlot(poly[3]), edge); } // (#1432) not by colour alone
                }
            }
            rlDrawRenderBatchActive();
            if (!queued) { rlEnableDepthMask(); rlEnableBackfaceCulling(); }
            rlPopMatrix();
        };
        if (!queued) { draw(); continue; }
        const Vector3 centre = Vector3Transform({ (lo0.x + 0.5f) * kCellSize, (lo0.y + 0.5f) * kCellSize, (lo0.z + 0.5f) * kCellSize }, model);
        const Matrix iv = MatrixInvert(rlGetMatrixModelview());
        Translucent_Submit(Vector3DistanceSqr(centre, { iv.m12, iv.m13, iv.m14 }), std::move(draw));
    }
}
// The part's real shape (#197): each footprint cell's faces (slopes, corners, beams as they will be), translucent
// green (or red: can't place) with their edges, inflated 2 cm about the cell centre so they stand off the blocks
// around them (#199), both sides drawn.
// cross: can't place - each face also gets its diagonals, a cue that doesn't depend on telling the colours apart (#1432).
// (#2581) In the translucent queue, sorted with the glass: drawn here, before the glass, a ghost in front of a glass
// wall was painted over by it. The queue culls each pass (the far faces, then the near ones), blends premultiplied
// and draws the lines in the front pass only. RAYLIBGAME_TRANSLUCENT=0: drawn here, both sides at once, as before.
void DrawShapeGhost(const Scene& world, const Planetoid& body, const Plot& p, const std::vector<std::pair<Int3, CellShape>>& cells, Color fill, Color edge, bool cross, const FreeXform* pose = nullptr) {
    const Matrix model = p.cellModel(body, world.renderOrigin);
    const bool queued = Translucent_Enabled();
    const bool turned = pose != nullptr; // (#3289) free decor: shifted by ox/oz, turned by yaw10 about its cell's centre
    const Vector2 shift = turned ? Vector2{ pose->ox * kCellSize / 16.0f, pose->oz * kCellSize / 16.0f } : Vector2{ 0, 0 };
    const float yaw = turned ? pose->yaw10 * 0.1f * DEG2RAD : 0.0f, sn = sinf(yaw), cs = cosf(yaw);
    auto draw = [model, cells, fill, edge, cross, queued, turned, shift, sn, cs]() {
        const bool lines = !queued || Translucent_FrontPass();
        auto pm = [queued](Color c) { return queued ? Color{ (unsigned char)(c.r * c.a / 255), (unsigned char)(c.g * c.a / 255), (unsigned char)(c.b * c.a / 255), c.a } : c; };
        const Color f = pm(fill), e = pm(edge);
        std::vector<std::vector<Vector3>> faces;
        rlDrawRenderBatchActive();
        rlPushMatrix();
        rlMultMatrixf(MatrixToFloat(model));
        if (!queued) { rlDisableBackfaceCulling(); rlDisableDepthMask(); }
        constexpr float kGrow = 1.0f + 0.04f / kCellSize; // 2 cm each side
        for (const auto& c : cells) {
            CellShapeFaces(c.second, faces);
            const Vector3 lo = { (float)c.first.x, (float)c.first.y, (float)c.first.z };
            auto toPlot = [&](Vector3 v) { // cell units -> plot metres, grown about the cell centre
                const Vector3 g = Vector3Add(Vector3Scale(Vector3Subtract(v, { 0.5f, 0.5f, 0.5f }), kGrow), { 0.5f, 0.5f, 0.5f });
                const Vector3 w = Vector3Scale(Vector3Add(lo, g), kCellSize);
                if (!turned) return w;
                const float px = (lo.x + 0.5f) * kCellSize, pz = (lo.z + 0.5f) * kCellSize, x = w.x - px, z = w.z - pz;
                return Vector3{ px + x * cs + z * sn + shift.x, w.y, pz - x * sn + z * cs + shift.y };
            };
            if (turned && lines) { // a line from the top's middle out past the front, so the turn reads on a square box
                const Vector3 top = toPlot({ 0.5f, 1.0f, 0.5f });
                DrawLine3D(top, Vector3Add(top, Vector3{ sn * 0.75f * kCellSize, 0.0f, cs * 0.75f * kCellSize }), e);
            }
            for (const auto& poly : faces) {
                for (size_t i = 1; i + 1 < poly.size(); ++i) DrawTriangle3D(toPlot(poly[0]), toPlot(poly[i]), toPlot(poly[i + 1]), f);
                if (!lines) continue;
                for (size_t i = 0; i < poly.size(); ++i) DrawLine3D(toPlot(poly[i]), toPlot(poly[(i + 1) % poly.size()]), e);
                if (cross && poly.size() >= 3) { // corner to the opposite corner (a triangle: each corner to the far edge's middle)
                    const size_t n = poly.size();
                    if (n >= 4) for (size_t i = 0; i < n / 2; ++i) DrawLine3D(toPlot(poly[i]), toPlot(poly[i + n / 2]), e);
                    else for (size_t i = 0; i < 3; ++i) DrawLine3D(toPlot(poly[i]), toPlot(Vector3Scale(Vector3Add(poly[(i + 1) % 3], poly[(i + 2) % 3]), 0.5f)), e);
                }
            }
        }
        rlDrawRenderBatchActive();
        if (!queued) { rlEnableDepthMask(); rlEnableBackfaceCulling(); }
        rlPopMatrix();
    };
    if (!queued || cells.empty()) { draw(); return; }
    const Int3 c0 = cells.front().first;
    const Vector3 centre = Vector3Transform({ (c0.x + 0.5f) * kCellSize, (c0.y + 0.5f) * kCellSize, (c0.z + 0.5f) * kCellSize }, model);
    const Matrix iv = MatrixInvert(rlGetMatrixModelview());
    Translucent_Submit(Vector3DistanceSqr(centre, { iv.m12, iv.m13, iv.m14 }), draw);
}

// (#3859 slice 1) The rift arch's outlines: within kRiftOutline of an unrepaired end that stands, each cell not filled
// shows its piece's shape, faint in its material's colour; a wrong block there is red with crosses (not by colour alone).
constexpr float kRiftOutline = 30.0f; // m: the reach of E at a rift end
constexpr const char* kRiftKeystoneFalls = "The keystone falls: fill the rest of the arch first";
constexpr const char* kRiftUnfilled = "The arch is not complete";
constexpr const char* kRiftHint = "Quartz and amethyst line pockets in solid rock, 8 m down or more; amethyst in limestone, sandstone or basalt.";
struct RiftOutline { uint64_t body = 0; RiftArch arch; };
std::vector<RiftOutline> riftOutlines; // as of the last UpdateRiftOutlines
std::string riftHover;                 // the outline under the crosshair: "Post: Quartz block"
bool riftHint = false;                 // the player lacks blocks for a shown arch
std::string riftWhole;                 // a filled, unlit arch: what to do, or the relics lacking

// (#3859) A joined client's copy of the built rift ends, as the server last sent them: read before a press or an answer is
// handled and for the outlines (applied here, not on receipt, so a test's client in a host's process changes nothing of the host's).
void SyncRiftRepaired(const NetClient& c) {
    Structures_ClearRiftRepaired();
    for (const auto& [key, e] : c.riftEnds)
        if (const Planetoid* b = Planetoid::findNet(e.body)) {
            Structures_SetRiftEndRepaired(b->name, e.end, e.repaired);
            const Plot* plot = e.plot && b->plots ? b->plots->byId(e.plot) : nullptr;
            Structures_SetRiftHostEnd(b->name, e.end, plot ? Vector3Normalize(plot->origin.toFloat()) : Vector3{ 0, 0, 0 });
        }
}

// The plot an arch is laid out on: its own, or (the stumps gone and the empty plot with them) one as it would be made.
const Plot* RiftFrame(const Planetoid& body, const RiftArch& arch, PlotSet& spare) {
    if (arch.plot && body.plots) return body.plots->byId(arch.plot);
    return spare.createAt(1, arch.ground);
}

// The blocks of `item` the player has, or can polish from what they carry (recipes.txt).
int RiftBlocksHeld(const std::string& item) {
    int n = inventory.count(item);
    if (item == "quartz_block") n += inventory.count("quartz") / 4;
    else if (item == "amethyst_block") n += inventory.count("amethyst") / 4;
    return n;
}

void UpdateRiftOutlines(Scene& world) {
    riftOutlines.clear();
    riftHover.clear();
    riftHint = false;
    riftWhole.clear();
    if (gNetRole == NetRole::Client && gNetClient) SyncRiftRepaired(*gNetClient);
    Planetoid* body = player.nearest;
    if (!body || ship.piloted) return;
    const auto* pf = dynamic_cast<const PlanetField*>(body->field.get());
    if (!pf) return;
    const Vector3 me = body->toLocalOf(player.position, world.renderOrigin);
    auto open = [&](int k) { return Structures_RiftEndBuilt(body->name, k) && !Structures_RiftEndRepaired(body->name, k); };
    if (!open(0) && !open(1)) return;
    const Vector3 start = Structures_BodyStart(*body);
    std::map<std::string, int> missing;
    // the distance first: the arch is laid out only by an end (they are kilometres apart)
    if (const int k = Structures_RiftEndAt(*body, start, me, kRiftOutline); k >= 0 && open(k)) {
        RiftOutline o;
        o.body = body->id;
        if (Structures_RiftArch(*body, start, k, o.arch)) {
            for (const RiftPiece& rp : o.arch.pieces)
                if (rp.state != RiftCell::Right && rp.part.material < BuildMaterialCount()) ++missing[GetBuildMaterial(rp.part.material).item];
            if (std::all_of(o.arch.pieces.begin(), o.arch.pieces.end(), [](const RiftPiece& rp) { return rp.state == RiftCell::Right; })) {
                const std::string lack = Structures_RiftMissing(*body, start, k, inventory);
                riftWhole = lack.empty() ? "The arch is whole: press E" : "The arch is whole. You need: " + lack;
            }
            riftOutlines.push_back(std::move(o));
        }
    }
    for (const auto& [item, n] : missing) riftHint = riftHint || RiftBlocksHeld(item) < n;
    if (riftOutlines.empty()) return;
    // The nearest unfilled cell under the crosshair, unless the arch's own blocks stand before it.
    Vector3 dir, ld; DVec3 lo;
    player.aimRay(world, *body, lo, ld, dir);
    float best = kRiftOutline;
    std::vector<std::pair<Int3, CellShape>> fp;
    for (const RiftOutline& o : riftOutlines) {
        PlotSet spare;
        const Plot* plot = RiftFrame(*body, o.arch, spare);
        if (!plot) continue;
        const Vector3 po = plot->toPlot(lo);
        const Vector3 pd = { Vector3DotProduct(ld, plot->east), Vector3DotProduct(ld, plot->up), Vector3DotProduct(ld, plot->north) };
        Int3 hitCell, face; float solid = 0.0f;
        const bool blocked = plot->raycast(lo, ld, kRiftOutline, hitCell, face, solid);
        for (const RiftPiece& rp : o.arch.pieces) {
            if (rp.state == RiftCell::Right) continue;
            Plot::Footprint(rp.part, fp);
            for (const auto& c : fp) {
                const Vector3 mn = { c.first.x * kCellSize, c.first.y * kCellSize, c.first.z * kCellSize };
                const RayCollision rc = GetRayCollisionBox(Ray{ po, pd }, BoundingBox{ mn, Vector3Add(mn, { kCellSize, kCellSize, kCellSize }) });
                if (!rc.hit || rc.distance >= best || (blocked && solid < rc.distance - 0.05f)) continue;
                best = rc.distance;
                const std::string item = rp.part.material < BuildMaterialCount() ? GetBuildMaterial(rp.part.material).item : "";
                const ItemDef* def = itemDB.find(item);
                riftHover = TextFormat("%s: %s", rp.keystone ? "keystone (place last)" : PartName(rp.part.type), def ? def->name.c_str() : item.c_str());
                if (!riftHover.empty()) riftHover[0] = (char)toupper((unsigned char)riftHover[0]); // part names are lower case
            }
        }
    }
}

void DrawRiftOutlines(Scene& world) {
    std::vector<std::pair<Int3, CellShape>> fp;
    for (const RiftOutline& o : riftOutlines) {
        Planetoid* body = Planetoid::find(o.body);
        if (!body) continue;
        PlotSet spare;
        const Plot* plot = RiftFrame(*body, o.arch, spare);
        if (!plot) continue;
        for (const RiftPiece& rp : o.arch.pieces) {
            if (rp.state == RiftCell::Right) continue;
            Plot::Footprint(rp.part, fp);
            const bool wrong = rp.state == RiftCell::Wrong;
            if (wrong) for (auto& c : fp) c.second = CellShape{}; // the whole cell: the piece's own shape would hide inside the block there
            const ItemDef* def = rp.part.material < BuildMaterialCount() ? itemDB.find(GetBuildMaterial(rp.part.material).item) : nullptr;
            const Color tint = wrong ? Ui().bad : def ? def->color : Ui().good;
            DrawShapeGhost(world, *body, *plot, fp, Fade(tint, wrong ? 0.30f : 0.20f), Fade(tint, 0.95f), wrong);
        }
    }
}

void DrawRiftHUD() {
    const int cx = GetScreenWidth() / 2;
    if (!riftHover.empty()) DrawText(riftHover.c_str(), cx - MeasureText(riftHover.c_str(), 20) / 2, GetScreenHeight() / 2 + 34, 20, RAYWHITE);
    if (!riftWhole.empty()) DrawText(riftWhole.c_str(), cx - MeasureText(riftWhole.c_str(), 18) / 2, GetScreenHeight() - 208, 18, RAYWHITE);
    if (riftHint) DrawText(kRiftHint, cx - MeasureText(kRiftHint, 18) / 2, GetScreenHeight() - 184, 18, SKYBLUE);
}
} // namespace

bool BuildTool_ApplyPart(Planetoid& body, Plot& plot, const Part& part, const std::string& placer) {
    if (!plot.canPlace(part)) return false;
    if (IsBeam(part.type)) { // a line of single cubes (#200): quicker to build, each removed on its own
        static std::vector<Part> cubes;
        Plot::SplitBeam(part, cubes);
        for (const Part& c : cubes) { const int idx = plot.place(c); if (idx >= 0 && !placer.empty()) plot.SetPlacer(idx, placer); } // (#3361)
    } else { const int idx = plot.place(part); if (idx >= 0 && !placer.empty()) plot.SetPlacer(idx, placer); } // (#3361)
    BuildTool_LayFoundation(body, plot, part);
    return true;
}

// (#1684) The part at `i` again with a new material; the edit is recorded (a remove, then the place at the index it lands on).
static void RematerialPart(Plot& plot, int i, uint8_t material, std::vector<PartEdit>* edits) {
    Part q = plot.parts[i];
    const auto d = plot.damage.find(i);
    const float damage = d == plot.damage.end() ? 0.0f : d->second; // remove() erases it: carried over (#1275)
    plot.remove(i);
    if (edits) edits->push_back({ true, i, {} });
    q.material = material;
    const int at = plot.place(q, true); // re-placing the part already there: a run cell must not delete it (#6786)
    if (at >= 0 && damage > 0.0f) plot.damage[at] = damage;
    if (edits) edits->push_back({ false, at, q });
}

int Dungeon_UnlockVault(Plot& plot, int partIndex, std::vector<PartEdit>* edits) {
    if (partIndex < 0 || partIndex >= (int)plot.parts.size() || !GateLocked(plot.parts[partIndex])) return 0;
    const Part g = plot.parts[partIndex];
    int opened = 0;
    for (int i = 0; i < (int)plot.parts.size(); ++i) { // both gates of the door (stacked: same column, 2 cells apart)
        const Part& q = plot.parts[i];
        if (!GateLocked(q) || q.origin.x != g.origin.x || q.origin.z != g.origin.z || abs(q.origin.y - g.origin.y) > 2) continue;
        RematerialPart(plot, i, 0, edits);
        ++opened;
    }
    return opened;
}

int Station_ToggleHatch(Plot& plot, int partIndex, std::vector<PartEdit>* edits) {
    if (partIndex < 0 || partIndex >= (int)plot.parts.size() || !IsHatchType(plot.parts[partIndex].type)) return -1;
    const bool open = HatchOpen(plot.parts[partIndex]);
    if (!open && plot.parts[partIndex].type == PartType::Airlock) { // the interlock: no airlock door opens while its pair is open
        const Int3 me = plot.parts[partIndex].origin;
        for (int i = 0; i < (int)plot.parts.size(); ++i) {
            const Part& q = plot.parts[i];
            if (i == partIndex || q.type != PartType::Airlock || !HatchOpen(q)) continue;
            const float dx = (float)(q.origin.x - me.x), dy = (float)(q.origin.y - me.y), dz = (float)(q.origin.z - me.z);
            if (sqrtf(dx * dx + dy * dy + dz * dz) * kCellSize <= kAirlockInterlock) return -2;
        }
    }
    RematerialPart(plot, partIndex, open ? 0 : 1, edits);
    return open ? 0 : 1;
}

int Dungeon_PullLever(Plot& plot, int partIndex, std::vector<PartEdit>* edits) {
    if (partIndex < 0 || partIndex >= (int)plot.parts.size() || plot.parts[partIndex].type != PartType::Lever || plot.parts[partIndex].material != 0) return -1;
    const Part lever = plot.parts[partIndex];
    std::vector<int> gates; // (collected first: opening replaces the parts)
    for (size_t i = 0; i < plot.parts.size(); ++i) {
        const Part& q = plot.parts[i];
        if (!GatePortcullis(q)) continue;
        const float dx = (float)(q.origin.x - lever.origin.x), dy = (float)(q.origin.y - lever.origin.y), dz = (float)(q.origin.z - lever.origin.z);
        if (sqrtf(dx * dx + dy * dy + dz * dz) * kCellSize <= 12.0f) gates.push_back((int)i);
    }
    RematerialPart(plot, partIndex, 1, edits); // pulled: the lever is placed again, material 1
    for (int i : gates) RematerialPart(plot, i, 0, edits);
    return (int)gates.size();
}

// (#900) Claims in a game this player runs (single player, or a host's own player): the player's team (a solo player is a
// team of one: made the first time it is needed), and the map's mirror of the claims, which a joined client gets from its
// server (MsgClaims) and a game run here builds from its own list when that changes.
static int LocalTeam() {
    int team = Teams_Of(PlayerId_Local());
    if (!team) team = Teams_CreateSolo(PlayerId_Local(), Settings_LocalNameOrDefault(settings.mpName));
    return team;
}
// (#2072) A machine type's alternate recipes that the local player's team has (a joined client: its team's, from the host).
static std::vector<std::string> TeamAltsFor(PartType type) {
    std::vector<std::string> out;
    if (!IsMachine(type)) return out;
    const int team = MachineAct_Remote() ? TeamStore_LocalTeam() : LocalTeam();
    for (const std::string& id : Factory::AltsOf(type)) if (Caches_TeamHasAlt(team, id)) out.push_back(id);
    return out;
}
static void RefreshLocalClaims() {
    if (gNetRole == NetRole::Client) return;
    static uint32_t seen = 0xFFFFFFFFu;
    if (Claims_Version() == seen) return;
    seen = Claims_Version();
    const int me = Teams_Of(PlayerId_Local());
    std::vector<ClaimView> list;
    for (const Claim& c : Claims_All()) {
        const TeamRecord* t = Teams_Find(c.team);
        ClaimView v;
        v.id = c.id; v.team = c.team; v.teamName = t && !t->name.empty() ? t->name : TextFormat("team %d", c.team);
        v.colour = Claims_TeamColour(c.team, t ? t->colour : 0);
        v.body = c.body; v.centre = c.centre; v.radius = c.radius;
        v.ours = me != 0 && c.team == me; v.allowed = me != 0 && Claims_Allows(c.team, me);
        list.push_back(std::move(v));
    }
    Claims_SetMirror(list);
}

// (#3771) Quest a6 "Build a research table": the player's own placement, counted on the acting player's side
// (BuildTool_Place runs where the player places), the pattern of MagicDiscovery_TookCircle.
static void BuildTool_CountArcaneTable(const Part& part) {
    if (part.type == PartType::ResearchTable) QuestBook_Count("arcane_table");
}

bool BuildTool_Place(Planetoid& body, Plot& plot, const Part& placed, bool charge) {
    // (#1427 L7a) a machine's material is its variant's step (0 for untiered ones: the shape material the build tool last held
    // never rides along)
    Part part = placed;
    if (IsMachine(part.type)) part.material = (uint8_t)std::clamp((int)part.material, 0, part.type == PartType::Anvil ? 2 : MachineTiers_MaxStep(part.type)); // (#5043) the anvil has steel (1) and tungsten steel (2) steps outside any tier family
    if (part.type == PartType::DockingPort) part.material = 1; // (#1275) placed as an open socket: the held shape material must not seal it
    if (IsMetalRotationType(part.type)) part.material = IsMetalPart(part) ? part.material : 0; // (#5636)
    if (part.type == PartType::Farmland) { GameUI_Toast("Farmland is tilled ground now: till soil with a shovel or hoe (RMB)"); return false; } // (#1085)
    if (!plot.canPlace(part)) return false;
    if (part.type == PartType::AnchorStone) { // (#6727) an anchor stone only holds near a ley node, so refuse before any charge
        const Vector3 at = plot.toBody({ (part.origin.x + 0.5f) * kCellSize, (part.origin.y + 0.5f) * kCellSize, (part.origin.z + 0.5f) * kCellSize });
        const ManaField* f = Magic_FieldFor(body);
        if (!f || !MagicMachines_NearLeyNode(*f, at)) { GameUI_Toast("An anchor stone needs a ley node within 8 m"); Audio_Play(Sfx::Error, 0.5f); return false; }
    }
    if (const std::string mix = Alchemy_PlaceRefusal(body.id, plot, part); !mix.empty()) { GameUI_Toast(mix.c_str()); Audio_Play(Sfx::Error, 0.5f); return false; } // (#3682)
    const PartType t = part.type;
    if (charge && ResearchGate_On() && !terrainTool.creative && !ResearchGate_PartAllowed(ResearchGate_Team(), t)) { // (#1271 L6b: a player's placing; creative and scripted placements are free)
        const ResearchNode* n = ResearchGate_NodeForPart(t);
        GameUI_Toast(TextFormat("Research %s first (Research tab)", n ? n->name.c_str() : "it"));
        Audio_Play(Sfx::Error, 0.5f);
        return false;
    }
    if (charge && ResearchGate_TomeBlocksPart(t)) { // (#1348: the tome's page that lists the machine; creative and scripted placements are free)
        const TomePage* pg = Tome_PageFor(std::string("machine:") + PartItem(part));
        GameUI_Toast(TextFormat("Write %s in the Tome first", pg ? pg->name.c_str() : "its page"));
        Audio_Play(Sfx::Error, 0.5f);
        return false;
    }
    // (#3859) The rift arch's keystone falls while the rest is not right: not placed, not charged.
    if (charge && Net_IsAuthority() && Structures_RiftKeystoneEarly(body, plot, part)) {
        GameUI_Toast(kRiftKeystoneFalls);
        Audio_Play(Sfx::KeystoneDrop, 0.6f, 0.6f);
        return false;
    }
    const char* item = PartItem(part);
    // (#900) A claim banner claims its ground for the placer's team here too, as a server does for a joined player (or it
    // is refused, nothing spent: over the budget, or over another team's claim).
    uint32_t claim = 0;
    if (const int tier = ClaimBannerTier(t); tier >= 0 && gNetRole != NetRole::Client) {
        const int team = LocalTeam();
        const Vector3 cellCentre{ (part.origin.x + 0.5f) * kCellSize, (part.origin.y + 0.5f) * kCellSize, (part.origin.z + 0.5f) * kCellSize };
        const int reached = std::max(1, (int)QuestBook_LocalState().visitedBodies.size()); // (the bodies stood on: the budget grows with them)
        std::string why;
        claim = Claims_Make(team, Claims_Budget(reached), body.name, plot.toBody(cellCentre), kClaimBannerAcross[tier] * 0.5f, (int64_t)time(nullptr), why);
        if (!claim) { GameUI_Toast(why.c_str()); Audio_Play(Sfx::Error, 0.5f); return false; }
    }
    if (charge && !terrainTool.creative && !inventory.remove(item, PartCostCount(t))) {
        GameUI_Toast(TextFormat("Need %d %s for a %s", PartCostCount(t), item, PartName(t)));
        Audio_Play(Sfx::Error, 0.5f);
        if (claim) Claims_Remove(claim);
        return false;
    }
    BuildTool_ApplyPart(body, plot, part, PlayerId_Local()); // (#3361) the placing player's uuid
    RecheckLocal(body, plot); // (#1429 PR 3) a part in a structure's air cell, or in the way
    if (claim) {
        Claims_SetBanner(claim, plot.id, plot.partAt(part.origin));
        PlotSet::MarkFounded(plot); // (#5422) a banner claims a generated plot too
        GameUI_Toast(TextFormat("Claimed the land %.0f m across around the banner (the map shows it)", kClaimBannerAcross[ClaimBannerTier(t)]));
    }
    BuildTool_CountArcaneTable(part);
    // (#3859) the last piece of a rift arch repairs it: the placer's relics, once
    if (int end = -1; charge && Net_IsAuthority() && Structures_RiftAfterPlace(body, plot, inventory, &end) == RiftRepairResult::Repaired) {
        if (gNetRole == NetRole::Host) Host_AnnounceRiftRepaired(body, end, plot.origin);
        GameUI_Toast("Rift repaired");
        Audio_Play(Sfx::Rift, 0.5f, 0.9f);
    }
    if (IsMachine(part.type) || IsRocketPart(part.type) || IsRotationPart(part.type)) QuestBook_NotePlaced(PartCostItem(part.type));
    if ((IsMachine(part.type) && part.material > 0) || IsMetalPart(part)) QuestBook_NotePlaced(item); // (#1427) a variant counts as its base and as itself
    return true;
}

// Breaking built parts: LMB held on a part for BreakHold() seconds (in build mode or out of it; a
// part in front of the ground takes the click from the terrain tool). A short hold, so a stray click
// never deletes a wall.
namespace {
    constexpr float kBreakHold0 = 0.45f;
    float BreakHold() { return kBreakHold0 / std::max(0.2f, SkillStat("break_speed")); } // (#919) Building's perks: a shorter hold
    const Plot* breakPlot = nullptr;
    int breakPart = -1;
    float breakHeld = 0.0f;
    bool breakAiming = false;
}

float BuildTool_BreakProgress() { return breakAiming && breakHeld > 0.0f ? std::min(1.0f, breakHeld / BreakHold()) : 0.0f; }
float BuildTool_BreakHold() { return BreakHold(); }
bool BuildTool_AimingPart() { return breakAiming; }

static int FloorDiv16(int v) { return v >= 0 ? v / 16 : -((15 - v) / 16); }

DecorDelta BuildTool_DecorKeys(const PlayerInput& in, Int3 forward) {
    const bool fine = in.down(Act::Sprint);
    const int step = fine ? 1 : 2, turn = fine ? 10 : 150; // 1/16 or 1/8 of a cell; 1 or 15 degrees
    const int f = (int)in.hit(Act::NudgeForward) - (int)in.hit(Act::NudgeBack), r = (int)in.hit(Act::NudgeRight) - (int)in.hit(Act::NudgeLeft);
    // (east, up, north) is a left-handed frame: the viewer's right of forward (x, z) is (z, -x).
    return { step * (f * forward.x + r * forward.z), step * (f * forward.z - r * forward.x), turn * ((int)in.hit(Act::Rotate) - (int)in.hit(Act::Flip)) };
}

DecorPose BuildTool_DecorNudge(Int3 cell, FreeXform x, DecorDelta d) {
    const int px = x.ox + d.dx, pz = x.oz + d.dz, cx = FloorDiv16(px), cz = FloorDiv16(pz);
    const int yaw = ((x.yaw10 + d.dyaw) % 3600 + 3600) % 3600;
    return { { cell.x + cx, cell.y, cell.z + cz }, { (uint8_t)(px - cx * 16), (uint8_t)(pz - cz * 16), (uint16_t)yaw } };
}

bool BuildTool_SetPlacedFree(Plot& plot, const Part& placed, const FreeXform& x) {
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(placed, fp);
    const int at = fp.empty() ? -1 : plot.partAt(fp[0].first);
    if (at < 0) return false;
    plot.freeX[at] = x;
    return true;
}

Plot* BuildTool_DecorHeld(const DecorHold& hold, const PlotSet& set, Vector3 eye, Vector3 look) {
    constexpr float kStep = 0.3f, kTurnCos = 0.9994f; // metres; about 2 degrees
    if (Vector3Distance(eye, hold.eye) > kStep || Vector3DotProduct(look, hold.look) < kTurnCos) return nullptr;
    FreeXform x{};
    for (const auto& pl : set.plots)
        if (pl.get() == hold.plot) return pl->freeXform(hold.part, x) ? pl.get() : nullptr;
    return nullptr;
}

// (#3289) The build keys place the selected part freely: decor, in an offline game, no blueprint up.
static bool DecorFreeMode() {
    return IsFreePlaceable((PartType)buildTool.part) && gNetRole == NetRole::Offline && !gBuildToolNetEdit && !Blueprint_Active();
}

int BuildTool_AutoOrient(int partType, Int3 target) {
    const PartType type = (PartType)partType;
    // The part's front - its local +z, where machines have their door - toward target (one of the 4 turns about up). (#1578) A
    // ladder is a thin frame against its cell's -x side: its climbing face (local +x) goes toward target, not its edge.
    const int col = type == PartType::Ladder ? 0 : 2;
    int o = 0;
    for (int k = 0; k < 4; ++k, o = RotateOrientation(o, 1)) {
        const int* m = Orientation(o);
        if (m[col] == target.x && m[3 + col] == target.y && m[6 + col] == target.z) return o;
    }
    return 0; // (straight up or down: no turn about up faces it)
}
int BuildTool_AimOrient() { return aim.plot || aim.newOrigin.x != 0.0f || aim.newOrigin.y != 0.0f || aim.newOrigin.z != 0.0f ? (int)aim.part.orient : -1; }
const Plot* BuildTool_AimPlacement(Vector3* newOrigin, Int3* origin) { if (newOrigin) *newOrigin = aim.newOrigin; if (origin) *origin = aim.part.origin; return aim.plot; }

// (#6951) A removed part's own refund: what does not fit drops at the feet, not lost.
static void GiveRemovedPart(const Part& removed) {
    const char* item = PartItem(removed);
    const double left = inventory.addAmount(item, PartCostCount(removed.type));
    if (left > 0.0 && Combat_Drop(LocalSession(), InvSlot{ item, (int64_t)(left * 100.0 + 0.5) })) inventory.overflowed = false; // (#6951) dropped, not lost: no "lost" toast
}

static void UpdateBreak(Scene& world, const PlayerInput& in) {
    breakAiming = false;
    Planetoid* body = player.nearest;
    if (!body || !body->plots || player.flyMode) { breakHeld = 0.0f; breakPart = -1; return; }
    Vector3 dir, ld; DVec3 lo;
    player.aimRay(world, *body, lo, ld, dir); // (F4, #1412: the eye in double with the frame path; the camera before)
    float best = buildTool.active ? buildTool.reach : terrainTool.reach;
    Plot* hitPlot = nullptr;
    Int3 hitCell{};
    for (auto& pl : body->plots->plots) {
        Int3 c, f; float d;
        if (pl->raycast(lo, ld, best, c, f, d)) { best = d; hitPlot = pl.get(); hitCell = c; }
    }
    if (!hitPlot) { breakHeld = 0.0f; breakPart = -1; return; }
    TerrainHit th;
    if (RaycastTerrain(world, Ray{ world.camera.position, dir }, best, th) && th.planetoid == body && th.distance < best * body->scale) { breakHeld = 0.0f; breakPart = -1; return; }
    const int part = hitPlot->partAt(hitCell);
    if (part < 0) { breakHeld = 0.0f; breakPart = -1; return; }
    breakAiming = true;
    if (!gPrimaryLatch.allows(in.down(Act::Primary))) { breakHeld = std::min(breakHeld, 0.0f); breakPart = -1; return; } // (#895: not after a break, until pressed again)
    if (const Contraption* drive = Contraption_Find(body->netId, hitPlot->id, part); drive && drive->state != kContraptionIdle) { breakHeld = 0.0f; breakPart = -1; if (in.hit(Act::Primary)) GameUI_Toast("The drive is holding a moving load"); return; } // (#3839)
    if (PartUnbreakable(hitPlot->parts[part])) { breakHeld = 0.0f; breakPart = -1; if (in.hit(Act::Primary)) GameUI_Toast(GateLocked(hitPlot->parts[part]) ? "Locked: it needs a dungeon key" : hitPlot->parts[part].type == PartType::Lever ? "The lever will not come loose" : "The portcullis is too heavy to break: look for a lever"); return; } // (#1641) a vault door, a portcullis or a lever: not broken
    if (Structures_RiftStump(*body, *hitPlot, part)) { breakHeld = 0.0f; breakPart = -1; if (in.hit(Act::Primary)) GameUI_Toast("The old stone will not come loose"); return; } // (#3859)
    if (hitPlot != breakPlot || part != breakPart) { breakPlot = hitPlot; breakPart = part; breakHeld = std::max(breakHeld, 0.0f); }
    breakHeld += GameFrameTime();
    if (breakHeld < BreakHold()) return;
    const Part removed = hitPlot->parts[part];
    if (gBuildToolNetEdit) { // joined (#330): the server removes it, refunds, and tells everyone
        gBuildToolNetEdit(*body, hitPlot, Vector3{}, removed, true, part, Vector3{});
        Audio_Play(Sfx::Dismantle, 0.5f, 1.3f);
        breakPart = -1;
        breakHeld = -0.15f;
        gPrimaryLatch.consume(); // (#895) the held button is used up
        return;
    }
    const uint32_t bannerClaim = ClaimBannerTier(removed.type) >= 0 && gNetRole != NetRole::Client ? Claims_OfBanner(body->name, hitPlot->id, part) : 0; // (#900)
    if (hitPlot->remove(part)) {
        if (!terrainTool.creative && IsMachine(removed.type)) Skills_NoteMachineRemoved(LocalSession().skills, (int)removed.type); // (#3361) a local break is noted against the anti-farm; the joined path returns above
        RecheckLocal(*body, *hitPlot); // (#1429 PR 3) a structure that lost a part unforms
        if (bannerClaim) { Claims_Remove(bannerClaim); GameUI_Toast("The banner is down: the land is no longer claimed"); }
        if (removed.type == PartType::Meteorite && !terrainTool.creative) { // (#177) space rock: nickel-iron, now and then platinum or iridium ore
            std::string what;
            for (const auto& [item, n] : Events_MeteoriteLoot()) { inventory.add(item.c_str(), n); what += TextFormat("%s+%d %s", what.empty() ? "" : ", ", n, item.c_str()); } // the authority rolls (#316)
            GameUI_Toast(("The meteorite breaks apart: " + what).c_str());
        } else if (!terrainTool.creative) GiveRemovedPart(removed);
        if (std::vector<std::pair<std::string, int>> drops; Structures_BreakLoot(*body, hitPlot->id, part, removed, drops)) { // (#1641 slice 2c) a dungeon urn or crate: its loot
            std::string what;
            for (const auto& [item, n] : drops) { inventory.add(item.c_str(), n); what += std::string(what.empty() ? "" : ", ") + std::to_string(n) + " " + item; }
            if (!drops.empty()) GameUI_Toast(("It breaks open: " + what).c_str());
        }
        Audio_Play(Sfx::Dismantle, 0.5f, 1.3f);
        // (#3859) a filled, unlit rift arch that lost a piece drops its keystone, back to the breaker
        if (const int key = gNetRole != NetRole::Client ? Structures_RiftKeystoneLoose(*body, *hitPlot) : -1; key >= 0) {
            const Part stone = hitPlot->parts[key];
            if (hitPlot->remove(key)) {
                if (!terrainTool.creative) GiveRemovedPart(stone); // (#6951) keystone overflow drops too
                GameUI_Toast("The keystone falls");
                Audio_Play(Sfx::KeystoneDrop, 0.6f, 0.6f);
            }
        }
    }
    breakPart = -1;
    breakHeld = -0.15f;
    gPrimaryLatch.consume(); // (#895, the user: holding on mined what was behind) the next part needs a new press
}

// (#919) Building XP: a part the player placed pays once it has stood 5 minutes (placing and breaking again pays nothing).
namespace {
    struct Placed { uint64_t body; uint32_t plot; Int3 origin; PartType type; double at; }; // (the body's id: never a pointer kept)
    std::vector<Placed> placedByPlayer;
    constexpr double kPartKept = 300.0; // s
    void TickPlacedParts(Scene& world) {
        if (placedByPlayer.empty() || SimTime() - placedByPlayer.front().at < kPartKept) return;
        const Placed p = placedByPlayer.front();
        placedByPlayer.erase(placedByPlayer.begin());
        for (auto& o : world.objects) {
            auto* b = dynamic_cast<Planetoid*>(o.get());
            if (!b || b->id != p.body || !b->plots) continue;
            const Plot* plot = b->plots->byId(p.plot);
            const int idx = plot ? plot->partAt(p.origin) : -1;
            if (idx >= 0 && plot->parts[idx].type == p.type && plot->parts[idx].origin == p.origin && gSkillEvent) gSkillEvent("part_kept", 1.0, Vector3{});
            break;
        }
    }
}
void BuildTool_NotePlacedByPlayer(Planetoid& body, const Plot& plot, const Part& part) {
    // (#1861) A beam is placed as the single cubes it splits into: those are what stand in the plot (a Beam record never
    // matched one, so beams never paid). Each cube counts, as cubes placed one by one do.
    if (IsBeam(part.type)) {
        std::vector<Part> cubes;
        Plot::SplitBeam(part, cubes);
        for (const Part& c : cubes) if (placedByPlayer.size() < 4096) placedByPlayer.push_back({ body.id, plot.id, c.origin, c.type, SimTime() });
        return;
    }
    if (placedByPlayer.size() < 4096) placedByPlayer.push_back({ body.id, plot.id, part.origin, part.type, SimTime() });
}

void BuildTool_BenchAimAt(Plot& plot, Int3 cell) {
    // The part's first footprint cell onto `cell`: a facing rotates the footprint about the origin cell's centre, which can
    // move it a cell off the origin (Plot::Footprint).
    aim.plot = &plot;
    aim.part.origin = { 0, 0, 0 };
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(aim.part, fp);
    aim.part.origin = fp.empty() ? cell : Int3{ cell.x - fp[0].first.x, cell.y - fp[0].first.y, cell.z - fp[0].first.z };
    aim.canPlace = plot.canPlace(aim.part);
}

void BuildTool_Update(Scene& world, const PlayerInput& in, bool usable) {
    TickPlacedParts(world);
    BuildTool_ApplyPendingFoundations(kFoundationFrameMs); // (#1183) a placement's foundations, a frame's share at a time
    if (!usable) { buildTool.active = false; breakAiming = false; breakHeld = 0.0f; BeltTool_Cancel(); return; }
    RefreshLocalClaims(); // (#900) the map's claims in a game run here
    if (BeltTool_Update(world, in)) { breakAiming = false; breakHeld = 0.0f; breakPart = -1; } // (#2054) on a belt or dragging one: LMB is the belt tool's
    else UpdateBreak(world, in);
    if (in.hit(Act::BuildMode)) {
        buildTool.active = !buildTool.active;
        buildTool.orientManual = false; // parts face you again (#196)
        buildTool.decor = {};
        decorHold = {};
        GameUI_Toast(buildTool.active ? "Build mode: Ctrl+wheel shape, parts face you (R/V rotate by hand), RMB place, hold LMB remove, B save blueprint, N blueprints (G to leave)" : "Build mode off");
    }
    if (buildTool.part != buildTool.autoPart) { buildTool.autoPart = buildTool.part; buildTool.orientManual = false; buildTool.decor = {}; decorHold = {}; } // another part: automatic facing
    aim = Aim{};
    if (!buildTool.active) return;
    if (BeltTool_On()) return; // (#2054) the conveyor lays belts: BeltTool_Update aimed and placed
    if (in.enabled) {
        const float wheel = in.wheel;
        // The wheel picks the shape (any shape from the selected material); machines come from the hotbar.
        const bool modWheel = IsKeyDown(KEY_LEFT_CONTROL) || IsKeyDown(KEY_RIGHT_CONTROL) || in.down(Act::AltMod); // #227: the plain wheel scrolls the hotbar; AltMod is the bound Alt (#1722)
        if (modWheel && IsShape((PartType)buildTool.part) && wheel != 0.0f) { // Ctrl/Alt + wheel: step through kShapes
            ShapePicker::CycleList(wheel > 0 ? 1 : -1); // (#3406) Favourites + Recent, every shape when both are empty
        }
        if (!DecorFreeMode() && (in.hit(Act::Rotate) || in.hit(Act::Flip))) { // (#3289) on free decor R/V turn its yaw instead
            if (!buildTool.orientManual) GameUI_Toast("Rotating by hand (parts face you again with the next part, or G)");
            buildTool.orientManual = true; // the orientation sticks from now on (#196); it starts from the automatic one shown
            buildTool.autoPart = buildTool.part;
            buildTool.orient = RotateOrientation(buildTool.orient, in.hit(Act::Rotate) ? 1 : 0);
            viewYaw += (in.hit(Act::Rotate) ? kPlotYawStep : -kPlotYawStep);
        }
    }
    Planetoid* body = player.nearest;
    if (!body) return;
    Vector3 dir, ld; DVec3 lo;
    player.aimRay(world, *body, lo, ld, dir); // (F4, #1412: the eye in double with the frame path; the camera before)
    aim.body = body;
    aim.part = { (PartType)buildTool.part, { 0, 0, 0 }, (uint8_t)buildTool.orient, (uint8_t)(IsMachine((PartType)buildTool.part) || IsMultiblockPart((PartType)buildTool.part) || IsMetalRotationType((PartType)buildTool.part) ? buildTool.variant : buildTool.material) }; // (#1427: a machine's variant; #1429: a multiblock part's list index)

    // Nearest part face along the ray, and the terrain.
    float bestPart = buildTool.reach;
    Plot* hitPlot = nullptr;
    Int3 hitCell{}, hitFace{};
    if (body->plots)
        for (auto& pl : body->plots->plots) {
            Int3 c, f; float d;
            if (pl->raycast(lo, ld, bestPart, c, f, d)) { bestPart = d; hitPlot = pl.get(); hitCell = c; hitFace = f; }
        }
    TerrainHit th;
    const bool terrain = RaycastTerrain(world, Ray{ world.camera.position, dir }, buildTool.reach, th) && th.planetoid == body;
    // A part bigger than a cell is centred on the aimed point across the face it is placed on (#196: a 2x2 machine hung
    // off one corner of the aimed cell). `normal` is the face's axis (a plot axis); the other two axes move the
    // footprint so its middle is nearest the hit point (in cells).
    auto centreOn = [&](Plot& pl, Int3 normal, const DVec3& hitBodyLocal, bool onGround = false) {
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(aim.part, fp);
        if (fp.size() <= 1) { aim.part.origin = Plot::SingleCellOrigin(aim.part, aim.part.origin); return; } // (#1630) its one cell where aimed, any orientation
        Int3 lo{ INT32_MAX, INT32_MAX, INT32_MAX }, hi{ INT32_MIN, INT32_MIN, INT32_MIN };
        for (const auto& c : fp) {
            lo = { std::min(lo.x, c.first.x), std::min(lo.y, c.first.y), std::min(lo.z, c.first.z) };
            hi = { std::max(hi.x, c.first.x), std::max(hi.y, c.first.y), std::max(hi.z, c.first.z) };
        }
        const Vector3 h = Vector3Scale(pl.toPlot(hitBodyLocal), 1.0f / kCellSize);
        // The shift that puts the footprint's middle nearest the hit, with hysteresis (#551): aimed near the halfway
        // point between two placements, the camera's bob flipped the box back and forth a cell every few frames. The
        // last shift is kept until the hit is 0.2 cells past the halfway point.
        // Compared in absolute cells: the aimed cell (the origin before the shift) changes as the hit moves.
        static struct { const Plot* plot = nullptr; PartType type = PartType::Count; uint8_t orient = 0; Int3 normal{}, origin{}; } last;
        const bool same = last.plot == &pl && last.type == aim.part.type && last.orient == aim.part.orient && last.normal == normal;
        constexpr float kKeep = 0.5f + 0.2f;
        auto place = [&](int base, float hv, int a, int b, int prev) {
            const float want = (float)base + hv - 0.5f * (float)(a + b + 1); // the origin that centres it exactly
            return same && fabsf(want - (float)prev) <= kKeep ? prev : base + (int)lroundf(want - (float)base);
        };
        Int3& o = aim.part.origin;
        if (normal.x == 0) o.x = place(o.x, h.x, lo.x, hi.x, last.origin.x);
        if (normal.y == 0) o.y = place(o.y, h.y, lo.y, hi.y, last.origin.y);
        if (normal.z == 0) o.z = place(o.z, h.z, lo.z, hi.z, last.origin.z);
        // On the ground (#771): the height is the cell just above the ground at the aim (the caller's o.y, from the hit
        // 0.2 cells up). On a slope that crossed a cell boundary as the aim moved, and the camera's bob flipped the box
        // up and down a cell every frame there. Keep the last height until the ground is 0.2 cells past the boundary.
        if (onGround && same && o.y != last.origin.y && abs(o.y - last.origin.y) == 1) {
            const float g = h.y + 0.2f;                                       // what o.y was taken from (cells)
            const float past = o.y > last.origin.y ? g - (float)o.y : (float)last.origin.y - g;
            if (past < 0.2f) o.y = last.origin.y;
        }
        last = { &pl, aim.part.type, aim.part.orient, normal, o };
    };
    // Automatic facing (#196, until R/V is pressed): the part's front (its local +z, where machines have their door)
    // turns toward the player - on a wall, out of the wall; on the ground or a floor, back along the view.
    auto faceToward = [&](Int3 target) {
        if (buildTool.orientManual) return;
        const int o = BuildTool_AutoOrient((int)aim.part.type, target);
        buildTool.orient = o;          // shown, and where a hand rotation starts from
        aim.part.orient = (uint8_t)o;
    };
    auto towardViewer = [&](const Plot& pl) {
        const float vx = Vector3DotProduct(ld, pl.east), vz = Vector3DotProduct(ld, pl.north);
        return fabsf(vx) > fabsf(vz) ? Int3{ vx > 0.0f ? -1 : 1, 0, 0 } : Int3{ 0, 0, vz > 0.0f ? -1 : 1 };
    };
    static Plot frame; // the frame of a plot not started yet
    if (hitPlot && (!terrain || bestPart <= th.distance)) {
        aim.plot = hitPlot;
        faceToward(hitFace.y == 0 ? hitFace : towardViewer(*hitPlot));
        static const bool stackFacing = !(getenv("RAYLIBGAME_LADDER_STACK_FACING") && getenv("RAYLIBGAME_LADDER_STACK_FACING")[0] == '0'); // (A/B)
        if (stackFacing && !buildTool.orientManual && aim.part.type == PartType::Ladder && hitFace.y != 0) { // (#1640) stacked on (or under) a ladder: its facing
            const int on = hitPlot->partAt(hitCell);
            if (on >= 0 && hitPlot->parts[on].type == PartType::Ladder) { aim.part.orient = hitPlot->parts[on].orient; buildTool.orient = aim.part.orient; }
        }
        aim.part.origin = { hitCell.x + hitFace.x, hitCell.y + hitFace.y, hitCell.z + hitFace.z };
        centreOn(*hitPlot, hitFace, lo + DVec3(Vector3Scale(ld, bestPart)));
        // A part bigger than a cell grows from its origin, and its rotation can reach back into the block aimed at or stand a
        // cell off it: flush against the aimed face, every cell in front of it (#1574: it slid only outward).
        aim.part.origin = Plot::FlushAgainstFace(aim.part, hitCell, hitFace);
        aim.removePlot = hitPlot;
        aim.removePart = hitPlot->partAt(hitCell);
    } else if (terrain) {
        const Vector3 ground = th.local;
        // The part's extent (cells, from its origin): a plot whose cells come within 6 m of any of it takes it, so a big
        // part never lands on a second, unaligned grid overlapping the first one's parts (#551).
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(aim.part, fp);
        Int3 flo{ 0, 0, 0 }, fhi{ 0, 0, 0 };
        for (const auto& c : fp) {
            flo = { std::min(flo.x, c.first.x), std::min(flo.y, c.first.y), std::min(flo.z, c.first.z) };
            fhi = { std::max(fhi.x, c.first.x), std::max(fhi.y, c.first.y), std::max(fhi.z, c.first.z) };
        }
        const float extent = (float)std::max({ fhi.x - flo.x, fhi.y - flo.y, fhi.z - flo.z }) * kCellSize;
        Plot* near = body->plots ? body->plots->plotFor(ground, 6.0f + extent, false) : nullptr;
        if (near) {
            aim.plot = near;
            faceToward(towardViewer(*near));
            // The cell just above the ground at the aim.
            aim.part.origin = near->cellAt(near->toPlot(Vector3Add(ground, Vector3Scale(near->up, 0.1f))));
            centreOn(*near, Int3{ 0, 1, 0 }, DVec3(ground), true); // on the ground: the bottom face's middle at the aim
        } else {
            // A new plot (#550): its grid starts at the aim, so the part grew from its corner there. Move the plot's
            // origin back along its east and north axes (as PlotSet::plotFor will set them) by half the footprint, so
            // the middle of the part's bottom face sits on the aim point.
            frame.up = Vector3Normalize(ground);
            aim.facing = ViewFacing(ld, frame.up); // (#1771) the player's view, turned by R/V
            PlotFrameFor(frame.up, aim.facing, frame.east, frame.north);
            faceToward(towardViewer(frame));
            aim.part.origin = { 0, 0, 0 };
            fp.clear();
            Plot::Footprint(aim.part, fp); // in the facing just chosen
            Vector3 lo{ 1e9f, 1e9f, 1e9f }, hi{ -1e9f, -1e9f, -1e9f };
            for (const auto& c : fp) {
                lo = Vector3Min(lo, Vector3{ (float)c.first.x, (float)c.first.y, (float)c.first.z });
                hi = Vector3Max(hi, Vector3{ (float)c.first.x + 1.0f, (float)c.first.y + 1.0f, (float)c.first.z + 1.0f });
            }
            const float mx = 0.5f * (lo.x + hi.x) * kCellSize, mz = 0.5f * (lo.z + hi.z) * kCellSize;
            aim.newOrigin = Vector3Subtract(ground, Vector3Add(Vector3Scale(frame.east, mx), Vector3Scale(frame.north, mz)));
            aim.newOrigin = Vector3Subtract(aim.newOrigin, Vector3Scale(frame.up, lo.y * kCellSize)); // its bottom on the ground
        }
    } else {
        return;
    }
    if (DecorFreeMode()) { // (#3289)
        const Vector3 eye{ (float)lo.x, (float)lo.y, (float)lo.z };
        if (Plot* held = body->plots ? BuildTool_DecorHeld(decorHold, *body->plots, eye, ld) : nullptr) {
            aim.removePlot = held; // the keys and the highlight stay on the item just moved
            aim.removePart = decorHold.part;
        } else decorHold = {};
        const Int3 back = towardViewer(aim.removePlot ? *aim.removePlot : aim.plot ? *aim.plot : frame), forward{ -back.x, 0, -back.z };
        const DecorDelta d = BuildTool_DecorKeys(in, forward);
        FreeXform x{};
        if (aim.removePlot && aim.removePart >= 0 && aim.removePlot->freeXform(aim.removePart, x)) { // aimed at free decor: the keys move it
            if (d.dx || d.dz || d.dyaw) {
                const Int3 from = aim.removePlot->parts[aim.removePart].origin;
                const DecorPose to = BuildTool_DecorNudge(from, x, d);
                const int moved = aim.removePlot->moveDecor(aim.removePart, to.cell, to.x);
                if (moved < 0) Audio_Play(Sfx::Error, 0.5f);
                else {
                    aim.removePart = moved;
                    if (!(to.cell == from)) {
                        decorHold = { aim.removePlot, moved, eye, ld };
                        BuildTool_LayFoundation(*body, *aim.removePlot, aim.removePlot->parts[moved]);
                        RecheckLocal(*body, *aim.removePlot);
                    }
                }
            }
        } else { buildTool.decor.dx += d.dx; buildTool.decor.dz += d.dz; buildTool.decor.dyaw = (buildTool.decor.dyaw + d.dyaw) % 3600; }
        const int* m = Orientation(aim.part.orient); // the yaw starts from the part's facing (its front, +z)
        const int facing = ((int)lroundf(atan2f((float)m[2], (float)m[8]) * RAD2DEG * 10.0f) + 3600) % 3600;
        const DecorPose pose = BuildTool_DecorNudge(aim.part.origin, FreeXform{ 0, 0, (uint16_t)facing }, buildTool.decor);
        aim.part.origin = pose.cell;
        aim.free = pose.x;
        aim.isFree = true;
    }
    if (aim.plot) aim.canPlace = aim.plot->canPlace(aim.part);
    else aim.canPlace = true;

    if (!in.enabled) return;
    if (Blueprint_Keys(body, aim.removePlot)) return; // B saves the plot looked at, N cycles blueprints
    if (gBuildToolNetEdit && in.hit(Act::Secondary) && (aim.canPlace || Blueprint_Active())) { // joined (#330): the server places and charges; a blueprint need not fit as the single held part
        if (const Blueprint* bp = Blueprint_Active()) {
            if (!aim.plot) { GameUI_Toast("Aim at an existing plot to place a blueprint on a server"); return; }
            const int n = gNetClient ? NetClient_QueueBlueprintParts(*gNetClient, *body, *aim.plot, bp->parts, aim.part.origin) : 0;
            GameUI_Toast(TextFormat("Sending %d parts of %s (the server places and charges each)", n, bp->name.c_str()));
            Audio_Play(Sfx::Build, 0.5f, 1.2f);
            return;
        }
        if (const std::string mix = aim.plot ? Alchemy_PlaceRefusal(body->id, *aim.plot, aim.part) : std::string(); !mix.empty()) { GameUI_Toast(mix.c_str()); Audio_Play(Sfx::Error, 0.5f); return; } // (#3682)
        gBuildToolNetEdit(*body, aim.plot, aim.newOrigin, aim.part, false, -1, aim.facing);
        Audio_Play(Sfx::Build, 0.5f, 1.2f);
        return;
    }
    if (const Blueprint* bp = Blueprint_Active(); bp && in.hit(Act::Secondary)) {
        Plot* target = aim.plot;
        if (!target) {
            if (!body->plots) body->plots = std::make_unique<PlotSet>();
            target = body->plots->found(aim.newOrigin, aim.facing);
        }
        std::string missing;
        // (#1018) What can't be paid for stays as ghosts, built from the inventory when you come by; placing the same
        // blueprint on its own ghosts again (nothing new to build) cancels them.
        const int ghostsBefore = Blueprint_GhostsOn(*target, *bp, aim.part.origin);
        const int n = Blueprint_Place(*body, *target, *bp, aim.part.origin, true, missing, true);
        if (n == 0 && ghostsBefore > 0) {
            const int gone = Blueprint_RemoveGhosts(*target, *bp, aim.part.origin);
            GameUI_Toast(TextFormat("Cancelled %d ghost part%s of %s", gone, gone == 1 ? "" : "s", bp->name.c_str()));
            return;
        }
        GameUI_Toast(missing.empty() ? TextFormat("Placed %d parts of %s", n, bp->name.c_str())
                                     : TextFormat("Placed %d parts; the rest are ghosts, built when you come by with %s (place again to cancel)", n, missing.c_str()));
        if (n > 0) { Audio_Play(Sfx::Build, 0.5f, 1.0f); viewYaw = 0.0f; }
        return;
    }
    if (in.hit(Act::Secondary) && aim.canPlace) {
        Plot* target = aim.plot;
        if (!target) {
            if (!body->plots) body->plots = std::make_unique<PlotSet>();
            target = body->plots->found(aim.newOrigin, aim.facing);
        }
        if (BuildTool_Place(*body, *target, aim.part, true)) {
            if (!terrainTool.creative && IsMachine(aim.part.type) && gSkillEvent && Skills_MachinePlacePays(LocalSession().skills, (int)aim.part.type)) gSkillEvent("machine_place", 1.0, Vector3{}); // (#3361) a hand-placed machine pays Engineering XP; blueprint, ghost and scripted placements go through BuildTool_Place without this
            if (aim.isFree) BuildTool_SetPlacedFree(*target, aim.part, aim.free); // (#3289)
            Audio_Play(Sfx::Build, 0.5f, 1.2f);
            BuildTool_NotePlacedByPlayer(*body, *target, aim.part);
            viewYaw = 0.0f;
        }
    } // LMB on a part: UpdateBreak (a short hold)
}

void BuildTool_Draw3D(Scene& world) {
    DrawStructureGhosts(world); // (#1429 PR 5) in build mode or out: the parts go in with the build tool
    DrawRiftOutlines(world);    // (#3859)
    BeltTool_Draw3D(world);     // (#2054) the conveyor in build mode: the belts laid and the run being dragged
    if (buildTool.active) Settlement_DrawRoomOutlines(world); // (#3775) aimed at anything or not, conveyor or not
    if (BeltTool_On()) return;
    if (!buildTool.active || !aim.body) return;
    Planetoid& body = *aim.body;
    const Plot* frame = aim.plot;
    if (!frame) {
        preview.origin = DVec3(aim.newOrigin);
        preview.up = Vector3Normalize(aim.newOrigin);
        PlotFrameFor(preview.up, aim.facing, preview.east, preview.north); // (#1771) the ghost's frame matches the plot to be made
        frame = &preview;
    }
    auto box = [&](const Plot& p, Int3 c, Color col) {
        // In plot coordinates under the plot's own double-precision model, as the blocks are drawn: float corners
        // 60 km out drifted off them and shook as the planet turned (#271).
        Vector3 v[8];
        for (int i = 0; i < 8; ++i) {
            // Inflated 2 cm so the lines stand off the faces of the blocks they outline (they z-fought, #199).
            constexpr float kPad = 0.02f;
            auto edge = [](int cell, int hi) { return (cell + hi) * kCellSize + (hi ? kPad : -kPad); };
            v[i] = { edge(c.x, i & 1), edge(c.y, (i >> 1) & 1), edge(c.z, (i >> 2) & 1) };
        }
        rlDrawRenderBatchActive();
        rlPushMatrix();
        rlMultMatrixf(MatrixToFloat(p.cellModel(body, world.renderOrigin)));
        const int e[12][2] = { { 0, 1 }, { 2, 3 }, { 4, 5 }, { 6, 7 }, { 0, 2 }, { 1, 3 }, { 4, 6 }, { 5, 7 }, { 0, 4 }, { 1, 5 }, { 2, 6 }, { 3, 7 } };
        for (auto& ed : e) DrawLine3D(v[ed[0]], v[ed[1]], col);
        rlPopMatrix();
    };
    auto ghost = [&](const Plot& p, const std::vector<std::pair<Int3, CellShape>>& cells, Color fill, Color edge, bool cross, const FreeXform* pose = nullptr) {
        DrawShapeGhost(world, body, p, cells, fill, edge, cross, pose);
    };
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(aim.part, fp);
    if (Blueprint_Active()) Blueprint_DrawGhost(body, *frame, aim.part.origin, Blueprint_Fits(*frame, *Blueprint_Active(), aim.part.origin), world.renderOrigin); // the whole blueprint instead of one part
    else ghost(*frame, fp, aim.canPlace ? Fade(Ui().good, 0.28f) : Fade(Ui().bad, 0.30f), aim.canPlace ? Ui().good : Ui().bad, !aim.canPlace, aim.isFree ? &aim.free : nullptr);
    if (aim.removePlot && aim.removePart >= 0) {
        Plot::Footprint(aim.removePlot->parts[aim.removePart], fp);
        for (const auto& c : fp) box(*aim.removePlot, c.first, Fade(ORANGE, 0.7f));
        if (FreeXform x{}; DecorFreeMode() && aim.removePlot->freeXform(aim.removePart, x)) ghost(*aim.removePlot, fp, Fade(ORANGE, 0.15f), ORANGE, false, &x); // (#3289) where it stands
    }
}

// Keep the hint block clear of the hotbar and vitals: unchanged unless it would intersect either (both axes), then above the highest x-overlapping obstacle (below if no room above).
std::vector<int> BuildHintYs(int prefFirstY, int count, int step, int fs, float lineW, Rectangle hotbar, Rectangle vitals, int screenH) {
    std::vector<int> ys;
    if (count <= 0) return ys;
    const int blockH = (count - 1) * step + fs;
    int first = prefFirstY;
    const Rectangle obstacles[2] = { hotbar, vitals };
    bool intersects = false;
    bool firstX = true;
    float minTop = 0.0f, maxBottom = 0.0f;
    for (const Rectangle& o : obstacles) {
        if (o.width <= 0.0f) continue; // absent
        if (!(10.0f < o.x + o.width && o.x < 10.0f + lineW)) continue;
        if (firstX || o.y < minTop) minTop = o.y;
        if (firstX || o.y + o.height > maxBottom) maxBottom = o.y + o.height;
        firstX = false;
        if ((float)first < o.y + o.height && o.y < (float)first + blockH) intersects = true;
    }
    if (intersects) {
        first = (int)minTop - 2 - blockH; // last line ends 2 px above the highest x-overlapping obstacle
        if (first < 0) first = (int)maxBottom + 2; // no room above: below the lowest instead
        const int maxFirst = std::max(0, screenH - blockH);
        first = std::clamp(first, 0, maxFirst);
    }
    for (int i = 0; i < count; ++i) ys.push_back(first + i * step);
    return ys;
}

// pure: the BUILD label's y; prefY unless its rect would overlap the first hint line, then 2 px above it.
int BuildLabelY(int prefY, int labelFs, int firstHintY, int hintFs) {
    if (prefY < firstHintY + hintFs && firstHintY < prefY + labelFs) return firstHintY - 2 - labelFs;
    return prefY;
}

void BuildTool_DrawHUD() {
    {   // The bar under the crosshair: a part breaking (amber, filling) or the swing recovering (white).
        const int bx = GetScreenWidth() / 2 - 30, by = GetScreenHeight() / 2 + 20, bw = 60;
        const float brk = BuildTool_BreakProgress(), cd = buildTool.active ? 0.0f : TerrainTool_Cooldown();
        if (brk > 0.0f || cd > 0.0f) {
            DrawRectangle(bx - 1, by - 1, bw + 2, 6, Fade(BLACK, 0.55f));
            if (brk > 0.0f) DrawRectangle(bx, by, (int)(bw * brk), 4, Color{ 255, 180, 60, 255 });
            else DrawRectangle(bx, by, (int)(bw * (1.0f - cd)), 4, Fade(RAYWHITE, 0.85f));
        }
    }
    DrawRiftHUD(); // (#3859)
    if (!buildTool.active) return;
    Blueprint_DrawHUD();
    const PartType t = (PartType)buildTool.part;
    const int cx = GetScreenWidth() / 2, cy = GetScreenHeight() / 2;
    DrawLine(cx - 8, cy, cx + 8, cy, RAYWHITE);
    DrawLine(cx, cy - 8, cx, cy + 8, RAYWHITE);
    if (BeltTool_On()) { BeltTool_DrawHUD(); return; } // (#2054)
    const Part p{ t, { 0, 0, 0 }, 0, (uint8_t)(IsMachine(t) || IsMultiblockPart(t) || IsMetalRotationType(t) ? buildTool.variant : buildTool.material) };
    const char* item = PartItem(p);
    const char* label = IsShape(t) ? TextFormat("%s %s", GetBuildMaterial(buildTool.material).name, PartName(t)) : IsMetalPart(p) ? TextFormat("%s %s", IsSteelPart(p) ? "steel" : "iron", PartName(t)) : PartName(t);
    const char* line = TextFormat("BUILD  %s  (%d %s, have %d)", label, PartCostCount(t), item, inventory.count(item));
    std::vector<std::string> lines;
    if (IsFreePlaceable(t)) // (#3289)
        lines.push_back(DecorFreeMode() ? std::string(TextFormat("Arrows nudge   %s / %s turn 15 deg   Shift: fine", PlayerInput_KeyName(PlayerInput_Binding(Act::Rotate)), PlayerInput_KeyName(PlayerInput_Binding(Act::Flip))))
                                        : std::string("Free placement is single player only, without a blueprint"));
    lines.push_back(IsShape(t) ? "Ctrl+wheel shape   wheel hotbar   R / V rotate   RMB place   LMB remove   G leave   1-0 hotbar"
                               : "R / V rotate   RMB place   LMB remove   G leave   1-0 hotbar");
    int fs = 20;
    while (fs > 12) {
        int widest = 0;
        for (const auto& line : lines) widest = std::max(widest, MeasureText(line.c_str(), fs));
        if (widest <= GetScreenWidth() - 16) break;
        fs -= 2;
    }
    int widestWidth = 0;
    for (const auto& line : lines) widestWidth = std::max(widestWidth, MeasureText(line.c_str(), fs));
    Rectangle hotbar{};
    if (settings.showHotbar) { // (#575) the strip's centre at settings.hudPos[kHudHotbar] (screen fractions)
        const int size = (int)(64 * GameUI_HudScale());
        const float w = kHotbarSlots * size + (kHotbarSlots - 1) * (int)(6 * GameUI_HudScale());
        const float cxHot = settings.hudPos[kHudHotbar][0] * GetScreenWidth();
        const float cyHot = settings.hudPos[kHudHotbar][1] * GetScreenHeight();
        hotbar = { cxHot - w * 0.5f, cyHot - size * 0.5f, w, (float)size };
    }
    Rectangle vitals{};
    if (settings.showVitals) { // (#575) top-left anchored at settings.hudPos[kHudVitals] (screen fractions)
        vitals = { settings.hudPos[kHudVitals][0] * GetScreenWidth(), settings.hudPos[kHudVitals][1] * GetScreenHeight(), 260.0f * GameUI_HudScale(), 110.0f * GameUI_HudScale() };
    }
    const std::vector<int> ys = BuildHintYs(GetScreenHeight() - 30 - (int)(lines.size() - 1) * 24, (int)lines.size(), 24, fs, (float)widestWidth, hotbar, vitals, GetScreenHeight());
    DrawText(line, cx - MeasureText(line, 22) / 2, BuildLabelY(GetScreenHeight() - 150, 22, ys.empty() ? GetScreenHeight() - 150 + 22 : ys[0], fs), 22, SKYBLUE);
    for (size_t i = 0; i < lines.size() && i < ys.size(); ++i) DrawText(lines[i].c_str(), 10, ys[i], fs, Fade(RAYWHITE, 0.7f));
}

// ---------------------------------------------------------------------------------------------
// Machines: look at one to see its state; I puts matching items in, O takes the outputs.
// ---------------------------------------------------------------------------------------------

namespace {
    struct MachineAim { uint64_t body = 0; uint32_t plot = 0; int part = -1; PartType type = PartType::Count; Int3 cell{ 0, 0, 0 }; } machineAim;
    bool machineAimPinned = false; // (#1796 tests) the aim is pinned: MachineInteract leaves machineAim alone
    int partsHudDraws = 0, partsHudKinds = 0; // (#1796 tests) frames the controller's parts list drew, and its part rows in the last
    std::string lastBearingLine; // (#5711 tests) the bearing readout line last drawn by Machine_DrawHUD
    std::string lastBearingSlowed; // (#5711 tests) the slowed line last drawn under it
    bool drewItemLines = false; // (#6478 tests) the common panel drew in:/out: lines on its last draw
    struct FarmAim { uint64_t body = 0; Vector3 local{}; bool on = false; } farmAim; // (#1085) farmland ground or a crop, aimed
    double handPumpAt = -10.0; // the last frame the hand pump was worked (GetTime), and the litres since this go began (#571)
    float handPumpLitres = 0.0f;
    double crankAt = -10.0; // (#1269) the last frame a hand crank was turned (GetTime)
    double crankSentAt = -10.0; // (#1311) joined: the last crank request (the host holds it 0.3 s: kCrankHoldTicks)
}
bool BuildTool_AimingCampfire() { return machineAim.part >= 0 && machineAim.type == PartType::Campfire; }
bool BuildTool_AimingController() { return machineAim.part >= 0 && machineAim.type == PartType::MbController; }
bool BuildTool_GhostShown(uint64_t body, uint32_t plot, Int3 controllerCell) {
    const StructureGhost g{ body, plot, controllerCell };
    return (wrenchGhostOn && wrenchGhost == g) || std::find(ghostsOn.begin(), ghostsOn.end(), g) != ghostsOn.end();
}
// (#5558) The alternates E picks for the aimed part: its own, or a formed controller's structure machine's.
static std::vector<std::string> TeamAltsForAim() {
    if (machineAim.type != PartType::MbController) return TeamAltsFor(machineAim.type);
    const Planetoid* b = Planetoid::find(machineAim.body);
    const Plot* p = b && b->plots ? b->plots->byId(machineAim.plot) : nullptr;
    if (!p || machineAim.part >= (int)p->parts.size() || !std::binary_search(p->formed.begin(), p->formed.end(), machineAim.part)) return {};
    const MbDef* d = Multiblock_DefForController(p->parts[machineAim.part]);
    for (int t = 0; d && t < (int)PartType::Count; ++t) {
        const char* name = PartMachineName((PartType)t);
        if (name && d->machine == name) return TeamAltsFor((PartType)t);
    }
    return {};
}
// (#2072) E: the next alternate recipe, then the base recipes.
static void PickNextAlt(const std::vector<std::string>& alts) {
    const MachineView v = Factory::View(machineAim.body, machineAim.plot, machineAim.part);
    const auto at = std::find(alts.begin(), alts.end(), v.alt);
    const std::string next = at == alts.end() ? alts[0] : at + 1 == alts.end() ? std::string() : *(at + 1);
    MachineAct_SetAlt(machineAim.body, machineAim.plot, machineAim.part, next);
    const CacheAlt* a = next.empty() ? nullptr : Caches_FindAlt(next);
    GameUI_Toast(a ? TextFormat("Alternate recipe: %s", a->name.c_str()) : "Base recipes");
}
// The look-at panel's recipe line.
static std::string AltLine(const std::string& alt) {
    const CacheAlt* a = alt.empty() ? nullptr : Caches_FindAlt(alt);
    const std::string name = a ? a->name.substr(0, a->name.find(" (")) : alt.empty() ? "base" : alt; // (the short name: the panel's width; the toast says the rest)
    return TextFormat("recipe: %s  (E: next alternate)", name.c_str());
}
bool BuildTool_AimingUsable() {
    if (machineAim.part < 0) return false;
    const PartType t = machineAim.type;
    if (t == PartType::Campfire || t == PartType::RuinCache || t == PartType::Lever || IsHatchType(t)) return true;
    if (!TeamAltsForAim().empty()) return true; // (#2072) E picks its next alternate recipe
    if (t != PartType::Gate) return false; // E acts on a gate only while it is a locked vault door (a fence gate: the inventory)
    Planetoid* gb = Planetoid::find(machineAim.body);
    Plot* gp = gb && gb->plots ? gb->plots->byId(machineAim.plot) : nullptr;
    return gp && machineAim.part < (int)gp->parts.size() && GateLocked(gp->parts[machineAim.part]);
}
PartType BuildTool_AimedType() { return machineAim.part >= 0 ? machineAim.type : PartType::Count; }

void BuildTool_TestAim(uint64_t body, uint32_t plot, int part, PartType type) { // (#1796 tests) pin the aim on a placed part until BuildTool_TestAimClear()
    machineAim = MachineAim{ body, plot, part, type, Int3{ 0, 0, 0 } };
    machineAimPinned = true;
    farmAim = FarmAim{}; // (a farm aim would draw its HUD instead)
}
void BuildTool_TestAimClear() { machineAimPinned = false; machineAim = MachineAim{}; } // (#1796 tests) release the pinned aim
RiftOutlineStats BuildTool_TestRiftOutlines() {
    RiftOutlineStats st;
    for (const RiftOutline& o : riftOutlines) {
        ++st.arches;
        for (const RiftPiece& rp : o.arch.pieces) { st.missing += rp.state == RiftCell::Missing; st.wrong += rp.state == RiftCell::Wrong; }
    }
    st.hover = riftHover;
    st.hint = riftHint;
    st.whole = riftWhole;
    return st;
}
int BuildTool_TestPartsHudDraws(int& kinds) { kinds = partsHudKinds; return partsHudDraws; } // (#1796 tests)
std::string BuildTool_TestBearingLine() { return lastBearingLine; } // (#5711 tests)
std::string BuildTool_TestBearingSlowedLine() { return lastBearingSlowed; } // (#5711 tests)
bool BuildTool_TestDrewItemLines() { return drewItemLines; } // (#6478 tests)

namespace {
// (#1716) Does RMB on the aimed part do something of its own (open a screen, work a pump, pull a lever...)? Cables and the
// look-only rotation parts (shafts, cogs, gauges) do nothing on RMB, so the held item's RMB may fire at them (a block placed
// against a shaft). In build mode RMB places parts instead, and no interactable takes it.
bool AimTakesRmb() {
    if (buildTool.active || machineAim.part < 0) return false;
    if (machineAim.type == PartType::Cable) return false;
    return !(IsRotationPart(machineAim.type) && !IsMachine(machineAim.type));
}
enum class RmbStart { None, Empty, Interactable };
RmbStart rmbStart = RmbStart::None; // where the RMB press that is still held began (as of the last Machine_Update)
void MachineInteract(Scene& world, const PlayerInput& in);
}

bool Interact_RmbConsumed() {
    if (rmbStart == RmbStart::None) return AimTakesRmb(); // not held at the last update: a press now lands on what is aimed
    return rmbStart == RmbStart::Interactable;
}

PlayerInput Interact_FilterRmb(const PlayerInput& in) {
    PlayerInput out = in;
    if (!Interact_RmbConsumed()) return Focus_FilterRmb(out); // (#2596) a held focus takes the click: it casts
    const uint64_t rmb = 1ull << (int)Act::Secondary;
    out.held &= ~rmb; out.pressed &= ~rmb; out.released &= ~rmb;
    return out;
}

bool Focus_CastsRmbRule(bool magic, bool buildMode, bool interactTakes, bool focusHeld) { return magic && !buildMode && !interactTakes && focusHeld; }
bool Focus_CastsRmb() {
    if (!Magic_Enabled()) return false;   // first: the foci table is never asked while magic is off
    const PlayerSession& s = LocalSession();
    const std::string& held = s.inventory.grid()[Inventory::kGrid + s.hotbar.selected].id;
    return Focus_CastsRmbRule(true, s.buildTool.active, Interact_RmbConsumed(), !held.empty() && Foci_Find(held) >= 0);
}
PlayerInput Focus_StripRmb(const PlayerInput& in, bool casts) { PlayerInput out = in; if (!casts) return out; const uint64_t rmb = 1ull << (int)Act::Secondary; out.held &= ~rmb; out.pressed &= ~rmb; out.released &= ~rmb; return out; }
PlayerInput Focus_FilterRmb(const PlayerInput& in) { return Focus_StripRmb(in, Focus_CastsRmb()); }

void Machine_Update(Scene& world, const PlayerInput& in) {
    if (!gContraptionNotice) gContraptionNotice = [](const char* text) { GameUI_Toast(text); }; // (#3839)
    MachineInteract(world, in);
    UpdateRiftOutlines(world); // (#3859)
    // (#1429 PR 5) The wrench's ghost: the controller last aimed at with the wrench held, until the wrench is put away.
    if (Hotbar_Slot(Hotbar_Selected()) != "wrench") wrenchGhostOn = false;
    else if (machineAim.part >= 0 && machineAim.type == PartType::MbController) {
        Planetoid* wb = Planetoid::find(machineAim.body);
        const Plot* wp = wb && wb->plots ? wb->plots->byId(machineAim.plot) : nullptr;
        if (wp && machineAim.part < (int)wp->parts.size()) { wrenchGhost = { machineAim.body, machineAim.plot, wp->parts[machineAim.part].origin }; wrenchGhostOn = true; }
    }
    // Latch where a held RMB began, after the aim is known: a press on empty space keeps its item working while held (a
    // shield, a telescope zoom swept over a chest), a press on an interactable stays the interactable's until released.
    if (!in.down(Act::Secondary)) rmbStart = RmbStart::None;
    else if (rmbStart == RmbStart::None) rmbStart = AimTakesRmb() ? RmbStart::Interactable : RmbStart::Empty;
}

namespace {
// (#3859) The server's answers about rift gates: the toasts and sounds the host's own player gets for the same outcome.
static void ShowRiftResults(Scene& world) {
    if (gNetRole != NetRole::Client || !gNetClient) return;
    while (!gNetClient->riftResults.empty()) {
        const MsgRiftResult m = gNetClient->riftResults.front();
        gNetClient->riftResults.pop_front();
        const bool own = m.session == gNetClient->welcome.session;
        switch (m.code) {
        case NetRiftCode::Repaired: if (own) GameUI_Toast("Rift repaired"); Audio_Play(Sfx::Rift, 0.5f, 0.9f); break;
        case NetRiftCode::Travelled: GameUI_Toast("The gate carries you through"); Audio_Play(Sfx::Rift, 0.5f, 0.9f); break;
        case NetRiftCode::NeedPieces: {
            std::string missing;
            if (Planetoid* body = Planetoid::findNet(m.body)) if (auto* field = dynamic_cast<const PlanetField*>(body->field.get())) {
                SyncRiftRepaired(*gNetClient);
                missing = Structures_RiftMissing(*body, field->findSpawnDir(body->seed), m.end, inventory);
            }
            GameUI_Toast(("You need: " + missing).c_str()); Audio_Play(Sfx::Error, 0.5f); break;
        }
        case NetRiftCode::NoCharge: GameUI_Toast("The gate needs a charge item"); Audio_Play(Sfx::Error, 0.5f); break;
        case NetRiftCode::NotRepaired: GameUI_Toast("The far end of the gate is not repaired"); break;
        case NetRiftCode::AlreadyRepaired: GameUI_Toast("Already repaired"); break;
        case NetRiftCode::Unfilled: GameUI_Toast(kRiftUnfilled); Audio_Play(Sfx::Error, 0.5f); break;
        case NetRiftCode::KeystoneDropped: if (own) GameUI_Toast(kRiftKeystoneFalls); Audio_Play(Sfx::KeystoneDrop, 0.6f, 0.6f); break;
        default: Audio_Play(Sfx::Error, 0.5f); break; // (NotNear)
        }
    }
}

void MachineInteract(Scene& world, const PlayerInput& in) {
    ShowRiftResults(world);
    if (machineAimPinned) return; // (#1796) a scenario pinned the aim: it lasts until BuildTool_TestAimClear()
    machineAim = MachineAim{};
    farmAim = FarmAim{};
    Machines_ClearForgeCursor(); // (#5123) set again below while a session's anvil is aimed
    Planetoid* body = player.nearest;
    if (!body || player.flyMode) return;
    Vector3 dir, ld; DVec3 lo;
    player.aimRay(world, *body, lo, ld, dir); // (F4, #1412: the eye in double with the frame path; the camera before)
    float best = 6.0f;
    if (body->plots) for (auto& pl : body->plots->plots) {
        Int3 c, f; float d;
        if (pl->raycast(lo, ld, best, c, f, d)) {
            const int part = pl->partAt(c);
            const PartType pt = part >= 0 ? pl->parts[part].type : PartType::Count;
            if (part >= 0 && (IsMachine(pt) || IsRotationPart(pt) || pt == PartType::HandPump || pt == PartType::Cable || pt == PartType::Bed || GateLocked(pl->parts[part]) || pt == PartType::Lever || IsHatchType(pt) || pt == PartType::MbController || pt == PartType::RuinCache || IsContraptionDrive(pt))) { // vault doors and levers (#1641); cables: their network (#570); beds (#800); shafts (#1269)
                best = d;
                machineAim = { body->id, pl->id, part, pt, c };
            }
        }
        // Chimneys stick out of the cells (#285): aimable too, when nearer.
        const Vector3 po = pl->toPlot(lo);
        const Vector3 pd = { Vector3DotProduct(ld, pl->east), Vector3DotProduct(ld, pl->up), Vector3DotProduct(ld, pl->north) };
        int dp = -1; float dd = 0.0f;
        if (Vector3Length(po) < 200.0f && Machine_RaycastDetails(*pl, po, pd, best, dp, dd)) {
            best = dd;
            machineAim = { body->id, pl->id, dp, pl->parts[dp].type };
        }
    }
    // Farmland (#1085): tilled ground, or a crop on it, nearer than any machine. I plants seeds you carry there, O harvests
    // the crop there.
    TerrainHit th;
    if (RaycastTerrain(world, Ray{ world.camera.position, dir }, best * body->scale, th) && th.planetoid == body && Farm_Aims(*body, th.local)) {
        machineAim = MachineAim{};
        farmAim = { body->id, th.local, true };
        if (!in.enabled) return;
        if (in.hit(Act::Insert)) Farm_Plant(*body, th.local);
        if (in.hit(Act::Extract)) Farm_Harvest(*body, th.local);
        return;
    }
    // (#3859 slice 3) Nothing aimed at: near an end of this body's rift pair, RMB (outside build mode) or E repairs it.
    if (machineAim.part < 0 && in.enabled && ((!buildTool.active && in.hit(Act::Secondary)) || in.hit(Act::Use))) {
        std::string missing;
        const Vector3 me = body->toLocalOf(player.position, world.renderOrigin);
        Vector3 start{ 0, 1, 0 }; // the body's start, as StartOf caches it in game
        if (auto* field = dynamic_cast<const PlanetField*>(body->field.get())) start = field->findSpawnDir(body->seed);
        if (gNetRole == NetRole::Client && gNetClient) SyncRiftRepaired(*gNetClient);
        switch (Structures_InteractRift(*body, start, me, 30.0f, inventory, missing)) {
        case RiftRepairResult::Repaired:
            if (gNetRole == NetRole::Host) Host_AnnounceRiftRepaired(*body, Structures_RiftEndAt(*body, start, me, 30.0f), DVec3(me));
            GameUI_Toast("Rift repaired"); Audio_Play(Sfx::Rift, 0.5f, 0.9f); break;
        case RiftRepairResult::MissingPieces: GameUI_Toast(("You need: " + missing).c_str()); Audio_Play(Sfx::Error, 0.5f); break;
        case RiftRepairResult::AlreadyRepaired: { // (#3860) A repaired gate travels to its paired end, costing one charge item.
            RiftTravel travel;
            switch (Structures_TravelRift(*body, start, me, 30.0f, inventory, travel)) {
            case RiftTravelResult::Travelled: {
                if (const auto* field = dynamic_cast<const PlanetField*>(body->field.get())) { // stand 1 m over the paired end's surface
                    const float r = field->radius + field->elevation(travel.destDir) + 1.0f;
                    player.position = body->toWorldD(DVec3(travel.destDir) * (double)r);
                    player.up = body->dirToWorld(travel.destDir);
                }
                GameUI_Toast("The gate carries you through"); Audio_Play(Sfx::Rift, 0.5f, 0.9f);
                break;
            }
            case RiftTravelResult::NoCharge: GameUI_Toast("The gate needs a charge item"); Audio_Play(Sfx::Error, 0.5f); break;
            case RiftTravelResult::NotRepaired: GameUI_Toast("The far end of the gate is not repaired"); break;
            case RiftTravelResult::NotNear: GameUI_Toast("Already repaired"); break;
            }
            break;
        }
        case RiftRepairResult::Unfilled: GameUI_Toast(kRiftUnfilled); Audio_Play(Sfx::Error, 0.5f); break;
        case RiftRepairResult::HostOnly: { // a joined client: the server decides, RiftResult answers
            const int end = Structures_RiftEndAt(*body, start, me, 30.0f);
            const NetRiftOp op = Structures_RiftEndRepaired(body->name, end) ? NetRiftOp::Travel : NetRiftOp::Complete;
            if (end < 0 || !gNetClient || !NetClient_SendRift(*gNetClient, op, body->netId, (uint8_t)end)) Audio_Play(Sfx::Error, 0.5f);
            break;
        }
        case RiftRepairResult::NotNear: break; // not at an end: the existing return below handles the press
        }
    }
    if (machineAim.part < 0 || !in.enabled) return;
    if (machineAim.type == PartType::MbController) { // (#1429 PR 3) the wrench (RMB, outside build mode) forms the structure around a controller; it opens nothing
        Planetoid* mb = Planetoid::find(machineAim.body);
        Plot* mp = mb && mb->plots ? mb->plots->byId(machineAim.plot) : nullptr;
        if (!mp || machineAim.part >= (int)mp->parts.size() || mp->parts[machineAim.part].type != PartType::MbController) return;
        if (in.hit(Act::Use)) { // (#1429 PR 5) E, in build mode too: its ghost on or off
            // (#5558) a formed structure with alternates: E picks one instead (its ghost has nothing left to show)
            if (const auto alts = TeamAltsForAim(); !alts.empty()) { PickNextAlt(alts); return; }
            const StructureGhost g{ machineAim.body, machineAim.plot, mp->parts[machineAim.part].origin };
            const auto it = std::find(ghostsOn.begin(), ghostsOn.end(), g);
            const bool show = it == ghostsOn.end();
            if (show) ghostsOn.push_back(g); else ghostsOn.erase(it);
            GameUI_Toast(show ? "Structure ghost shown (E on the controller hides it)" : "Structure ghost hidden");
            return;
        }
        if (in.hit(Act::Insert)) { // (#1429 PR 5) I: craft the parts the structure still needs, through the planner
            const MbDef* def = nullptr;
            const MbResult r = Multiblock_CheckController(*mp, machineAim.part, &def);
            if (def) CraftMissing(Multiblock_Plan(*def, Multiblock_All(), r).need);
            return;
        }
        if (buildTool.active || !in.hit(Act::Secondary)) return;
        if (Hotbar_Slot(Hotbar_Selected()) != "wrench") { GameUI_Toast("Hold a wrench and right-click the controller to form the structure"); return; }
        if (gFormRequest) gFormRequest(*mb, *mp, machineAim.part); // joined: the server checks it and tells everyone
        else FormLocally(*mb, *mp, machineAim.part);
        return;
    }
    if (machineAim.type == PartType::Gate) { // (#1641) a vault door: RMB (outside build mode) or E opens it with a dungeon_key, which it takes
        if (!((!buildTool.active && in.hit(Act::Secondary)) || in.hit(Act::Use))) return;
        Planetoid* gb = Planetoid::find(machineAim.body);
        Plot* gp = gb && gb->plots ? gb->plots->byId(machineAim.plot) : nullptr;
        if (!gp || machineAim.part >= (int)gp->parts.size() || !GateLocked(gp->parts[machineAim.part])) return;
        if (inventory.count("dungeon_key") <= 0) { GameUI_Toast("Locked: it needs a dungeon key"); Audio_Play(Sfx::Error, 0.5f); return; }
        if (MachineAct_Remote()) { gMachineRequest(machineAim.body, machineAim.plot, machineAim.part, kMachineActUnlockVault, std::string(), 0, 0, 0); return; } // (#1684) joined: the host unlocks, takes the key and tells everyone
        inventory.remove("dungeon_key", 1);
        std::vector<PartEdit> edits;
        Dungeon_UnlockVault(*gp, machineAim.part, &edits);
        if (gNetRole == NetRole::Host) Host_BroadcastPartEdits(*gb, *gp, edits); // (#1684) a host's own player: the clients get it too
        GameUI_Toast("The vault door unlocks");
        Audio_Play(Sfx::VaultUnlock, 0.4f, 0.7f);
        return;
    }
    if (machineAim.type == PartType::Lever) { // (#1641 slice 2c) RMB (outside build mode) or E pulls it: every portcullis within 12 m of it in its plot opens
        if (!((!buildTool.active && in.hit(Act::Secondary)) || in.hit(Act::Use))) return;
        Planetoid* lb = Planetoid::find(machineAim.body);
        Plot* lp = lb && lb->plots ? lb->plots->byId(machineAim.plot) : nullptr;
        if (!lp || machineAim.part >= (int)lp->parts.size() || lp->parts[machineAim.part].type != PartType::Lever) return;
        if (lp->parts[machineAim.part].material != 0) { GameUI_Toast("The lever is already down"); return; }
        if (MachineAct_Remote()) { gMachineRequest(machineAim.body, machineAim.plot, machineAim.part, kMachineActPullLever, std::string(), 0, 0, 0); return; } // (#1684) joined: the host pulls it and tells everyone
        std::vector<PartEdit> edits;
        const int gates = Dungeon_PullLever(*lp, machineAim.part, &edits);
        if (gNetRole == NetRole::Host) Host_BroadcastPartEdits(*lb, *lp, edits); // (#1684)
        GameUI_Toast(gates <= 0 ? "The lever clicks, and nothing happens" : "Somewhere, a gate grinds open");
        Audio_Play(Sfx::LeverPull, 0.5f, 0.5f);
        return;
    }
    if (IsHatchType(machineAim.type)) { // (#1275) RMB (outside build mode) or E swings it open or shut
        if (!((!buildTool.active && in.hit(Act::Secondary)) || in.hit(Act::Use))) return;
        Planetoid* hb = Planetoid::find(machineAim.body);
        Plot* hp = hb && hb->plots ? hb->plots->byId(machineAim.plot) : nullptr;
        if (!hp || machineAim.part >= (int)hp->parts.size() || !IsHatchType(hp->parts[machineAim.part].type)) return;
        if (MachineAct_Remote()) { gMachineRequest(machineAim.body, machineAim.plot, machineAim.part, kMachineActToggleHatch, std::string(), 0, 0, 0); return; } // joined: the host flips it and tells everyone
        std::vector<PartEdit> edits;
        const int open = Station_ToggleHatch(*hp, machineAim.part, &edits);
        if (open == -2) { GameUI_Toast("Interlocked: the other door of the lock is open"); Audio_Play(Sfx::Error, 0.5f); return; }
        if (gNetRole == NetRole::Host) Host_BroadcastPartEdits(*hb, *hp, edits);
        GameUI_Toast(open ? "The hatch swings open" : "The hatch seals shut");
        SpaceSound_Play(open ? SpaceCue::HatchOpen : SpaceCue::HatchShut);
        return;
    }
    if (IsContraptionDrive(machineAim.type)) { // (#3839 C1) piston or bearing: E or RMB (outside build mode) registers it as a drive, or releases it. Joined: the host does it
        if (!((!buildTool.active && in.hit(Act::Secondary)) || in.hit(Act::Use))) return;
        Planetoid* pb = Planetoid::find(machineAim.body);
        Plot* pp = pb && pb->plots ? pb->plots->byId(machineAim.plot) : nullptr;
        if (!pp || machineAim.part >= (int)pp->parts.size() || !IsContraptionDrive(pp->parts[machineAim.part].type)) return;
        if (MachineAct_Remote()) { gMachineRequest(machineAim.body, machineAim.plot, machineAim.part, kMachineActDrive, std::string(), 0, 0, 0); return; }
        if (const Contraption* reg = Contraption_Find(pb->netId, pp->id, machineAim.part)) {
            if (reg->state != kContraptionIdle) { GameUI_Toast("The drive is holding a moving load"); return; }
            if (reg->progress != 0) { GameUI_Toast("The drive is extended: cut its power and let it come back first"); return; }
            Contraption c = *reg;
            Contraption_Disassemble(*pp, c);
            GameUI_Toast("Released");
            return;
        }
        if (pb->vehicle || pb->ringRock >= 0) { GameUI_Toast("The ground here is too loose for a drive"); return; }
        Contraption c;
        const char* why = nullptr;
        if (Contraption_Assemble(*pp, pb->netId, machineAim.part, c, &why, gNetRole == NetRole::Host ? LocalTeam() : 0)) GameUI_Toast("Drive engaged: power moves the load");
        else GameUI_Toast(why ? why : "Nothing to move");
        return;
    }
    if (machineAim.type == PartType::RuinCache) { // (#2072) hold E (kCacheHoldSeconds) to open it; letting go or looking away starts over
        static struct { uint64_t body = 0; uint32_t plot = 0; int part = -1; float t = 0.0f; double at = -1.0; } h;
        Planetoid* cb = Planetoid::find(machineAim.body);
        Plot* cp = cb && cb->plots ? cb->plots->byId(machineAim.plot) : nullptr;
        if (!cp || machineAim.part >= (int)cp->parts.size()) return;
        const Part q = cp->parts[machineAim.part];
        if (in.hit(Act::Use)) {
            if (CacheOpened(q)) { GameUI_Toast("Opened already: empty"); return; }
            const std::string missing = CacheMissing(*cb, *cp, machineAim.part, inventory);
            if (!missing.empty()) { GameUI_Toast(missing.c_str()); Audio_Play(Sfx::Error, 0.5f); return; }
        }
        if (!in.down(Act::Use) || CacheOpened(q) || !CacheMissing(*cb, *cp, machineAim.part, inventory).empty()) { h.part = -1; return; }
        const bool same = h.part == machineAim.part && h.body == machineAim.body && h.plot == machineAim.plot && GetTime() - h.at < std::max(0.2, 3.0 * (double)GetFrameTime()); // (a slow frame of 0.6 s must not read as a let-go)
        if (!same) { h = { machineAim.body, machineAim.plot, machineAim.part, 0.0f, 0.0 }; Audio_Play(Sfx::CacheOpen, 0.35f, 0.6f); }
        h.at = GetTime();
        h.t += GameFrameTime();
        RuinCache_SetHold(h.t / kCacheHoldSeconds);
        if (h.t < kCacheHoldSeconds) return;
        h.part = -1;
        RuinCache_SetHold(-1.0f);
        if (MachineAct_Remote()) { gMachineRequest(machineAim.body, machineAim.plot, machineAim.part, kMachineActOpenCache, std::string(), 0, 0, 0); return; } // joined: the host opens it
        std::vector<CacheRoll> rolls;
        std::vector<std::pair<std::string, int>> overflow;
        std::vector<PartEdit> edits;
        std::string why;
        CacheGear gear; // (#3352) the gear drop: the local player (0), rolled with this player's combat level
        gear.combatLevel = Skills_CombatLevel(LocalSession().skills);
        std::vector<CacheGear> others; // (#3421) a host: the joined players near the cache roll too
        if (gNetRole == NetRole::Host) others = Host_CacheNearby(*cb, cp->toBody({ (q.origin.x + 0.5f) * kCellSize, (q.origin.y + 0.5f) * kCellSize, (q.origin.z + 0.5f) * kCellSize }), 0);
        if (!Cache_Open(*cb, *cp, machineAim.part, inventory, LocalTeam(), rolls, overflow, &edits, &why, &gear, &others)) { if (!why.empty()) GameUI_Toast(why.c_str()); return; }
        if (gNetRole == NetRole::Host) Host_BroadcastPartEdits(*cb, *cp, edits); // everyone sees it opened
        for (const auto& [item, n] : overflow) Combat_Drop(LocalSession(), InvSlot{ item, (int64_t)n * 100 });
        for (const InvSlot& s : gear.found) if (inventory.addInstance(s.id, s.data) < 0) Combat_Drop(LocalSession(), s); // (#3352) a full bag drops it at the player
        Host_CacheDeliver(others); // (#3421)
        std::vector<std::string> lines;
        for (const CacheRoll& r : rolls) lines.push_back(r.text);
        RuinCache_ShowResult(CacheKindOf(q), lines);
        Audio_Play(Sfx::Pickup, 0.6f, 0.8f);
        return;
    }
    if (machineAim.type == PartType::Cable) return; // looked at only: its panel shows the network (#570)
    // (#1613, the user's rules) RMB on an anvil: with a hammer in hand, hold to strike; with anything else, a press puts one on
    // it (the workpiece, drawn on the anvil); empty-handed, a press takes it off (the finished piece first).
    if (machineAim.type == PartType::Anvil && !buildTool.active && in.hit(Act::Secondary) && !BuildTool_IsHammer(terrainTool.heldTool)) {
        const std::string held = Hotbar_Slot(Hotbar_Selected());
        const AnvilRmb r = BuildTool_AnvilRmb(machineAim.body, machineAim.plot, machineAim.part, inventory.count(held) > 0 ? held : std::string());
        if (r == AnvilRmb::Refused) { const auto* d = itemDB.find(held); GameUI_Toast(TextFormat("The anvil doesn't work %s", d ? d->name.c_str() : held.c_str())); }
        else if (r == AnvilRmb::Nothing) GameUI_Toast("Nothing on the anvil: RMB with a metal puts it on, hold RMB with a hammer to forge");
        else Audio_Play(Sfx::AnvilPlace, 0.4f, r == AnvilRmb::Put ? 0.8f : 1.2f);
        return;
    }
    // (#1613 slice 3) a head's forge session is the player's to play (forgeplay.cpp): RMB is one stroke at the cursor
    const ForgeAimRay forgeAim{ lo, ld }; // (#5123)
    if (machineAim.type == PartType::Anvil && !buildTool.active && ForgePlay_Update(machineAim.body, machineAim.plot, machineAim.part, BuildTool_IsHammer(terrainTool.heldTool), in.hit(Act::Secondary), in.down(Act::Secondary), &forgeAim)) return;
    if (machineAim.type == PartType::Anvil && !buildTool.active && in.down(Act::Secondary) && BuildTool_IsHammer(terrainTool.heldTool)) { // (#1271 L2) hold RMB to hammer
        static double nextStrike = 0.0, nextHint = 0.0;
        if (GetTime() < nextStrike) return;
        const AnvilStrike r = BuildTool_StrikeAnvil(machineAim.body, machineAim.plot, machineAim.part);
        if (r == AnvilStrike::Ok) { Audio_Play(Sfx::AnvilStrike, 0.45f, 1.6f); nextStrike = GetTime() + 0.45; }
        else if (GetTime() >= nextHint) {
            GameUI_Toast(r == AnvilStrike::NoHammer ? "Hammering needs a smith's hammer in hand (craft one: Tab)" : "This metal needs a better hammer");
            nextHint = GetTime() + 2.0;
        }
        return;
    }
    if (machineAim.type == PartType::HandCrank) { // (#1269) hold RMB (outside build mode) to turn it
        if (!buildTool.active && in.down(Act::Secondary)) {
            if (!MachineAct_Remote()) Factory::Crank(machineAim.body, machineAim.plot, machineAim.part);
            else if (GetTime() - crankSentAt >= kCrankSendEvery) { gMachineRequest(machineAim.body, machineAim.plot, machineAim.part, kMachineActCrank, std::string(), 0, 0, 0); crankSentAt = GetTime(); } // (#1311)
            crankAt = GetTime();
        }
        return;
    }
    if (IsRotationPart(machineAim.type) && !IsMachine(machineAim.type)) return; // shafts, cogs, gearboxes, gauges: looked at only
    if (machineAim.type == PartType::HandPump) {
        // Hand pump (#280): hold RMB (outside build mode) to work it; the water goes down its pipes at the next pass.
        if (!buildTool.active && in.down(Act::Secondary)) {
            Waterworks_HandPump(machineAim.body, machineAim.plot, machineAim.part, GameFrameTime());
            if (GetTime() - handPumpAt > 1.0) handPumpLitres = 0.0f; // a new go
            handPumpAt = GetTime(); handPumpLitres += kHandPumpRate * 1000.0f * GameFrameTime(); // the HUD's feedback (#571)
            static double nextSound = 0.0;
            if (GetTime() > nextSound) { Audio_Play(Sfx::HandPump, 0.25f, 0.6f); nextSound = GetTime() + 0.6; }
        }
        return;
    }
    if (machineAim.type == PartType::Campfire && in.hit(Act::Use)) {
        // (#1103) E on a campfire lights it or puts it out, as its screen's button does (E elsewhere opens the game window)
        const MachineView v = Factory::View(machineAim.body, machineAim.plot, machineAim.part);
        const bool burning = v.status == MachineStatus::Working;
        if (burning || v.fuelSlot.second > 0 || v.energy > 0) {
            MachineAct_SetFire(machineAim.body, machineAim.plot, machineAim.part, !burning);
            GameUI_Toast(burning ? "Campfire put out" : "Campfire lit");
        } else GameUI_Toast("The campfire needs fuel to light");
        return;
    }
    if (in.hit(Act::Use)) { // (#2072) E on a machine with alternate recipes the team has: the next one (then the base recipes)
        const std::vector<std::string> alts = TeamAltsForAim();
        if (!alts.empty()) { PickNextAlt(alts); return; }
    }
    if (machineAim.type == PartType::Bed) {
        // A bed (#800): RMB (outside build mode) makes it your spawn; in a joined game the server sets it.
        if (!buildTool.active && in.hit(Act::Secondary)) {
            Planetoid* bb = Planetoid::find(machineAim.body);
            Plot* bp = bb && bb->plots ? bb->plots->byId(machineAim.plot) : nullptr;
            if (bb && bp) {
                if (gBedUseRequest) gBedUseRequest(*bb, *bp, machineAim.part);
                else Survival_SetBedFor(survival, *bb, *bp, machineAim.part, true);
            }
        }
        return;
    }
    // RMB (outside build mode, where RMB places parts) opens the machine's own screen: its slots
    // beside the inventory, like the player's.
    if (!buildTool.active && in.hit(Act::Secondary)) {
        // (#1254) phials in hand on an alchemy vessel: empty ones fill from it, full ones pour in
        if (Alchemy_UsePhials(machineAim.body, machineAim.plot, machineAim.part, machineAim.type, Hotbar_Slot(Hotbar_Selected()))) { Audio_Play(Sfx::PhialUse, 0.4f, 1.4f); return; }
        GameUI_OpenContainer(machineAim.body, machineAim.plot, machineAim.part, (int)machineAim.type);
        Audio_Play(Sfx::ContainerOpen, 0.3f, 1.0f);
        return;
    }
    if (in.hit(Act::Insert) && (machineAim.type == PartType::SteamLab || (machineAim.type >= PartType::LvLab && machineAim.type <= PartType::HvLab))) {
        if (MachineAct_Remote()) { gMachineRequest(machineAim.body, machineAim.plot, machineAim.part, kMachineActHandIn, std::string(), 0, 0, 0); return; } // (#3907) joined: the host runs it
        if (ResearchGate_HandIn() > 0) return; // (#1271 L6b-2)
    }
    if (in.hit(Act::Insert)) {
        // Everything in the inventory the machine might take: fuel for generators, recipe inputs,
        // anything for a chest (the simulation hands back what does not fit).
        // A chest takes everything (#568) but tools and what is on the hotbar, as the chest screen's "Put in all".
        if (MachineAct_Remote()) gMachineRequest(machineAim.body, machineAim.plot, machineAim.part, 2, std::string(), 0, 0, 0); // (#332) the server puts in all it takes
        const auto all = MachineAct_Remote() ? decltype(inventory.all()){} : inventory.all(); // copy: we remove while walking it
        for (const auto& kv : all) {
            if (kv.second <= 0 || !Factory::Accepts(machineAim.type, kv.first)) continue;
            if (machineAim.type == PartType::Chest) {
                bool bound = false;
                for (int s = 0; s < Inventory::kHotbar; ++s) bound = bound || Hotbar_Slot(s) == kv.first;
                if (bound || KindOf(kv.first) == ItemKind::Tool) continue;
            }
            if (inventory.remove(kv.first, kv.second)) MachineAct_Insert(machineAim.body, machineAim.plot, machineAim.part, kv.first, kv.second);
        }
        Audio_Play(Sfx::ItemMove, 0.4f, 0.8f);
    }
    if (in.hit(Act::Extract)) { MachineAct_Extract(machineAim.body, machineAim.plot, machineAim.part); Audio_Play(Sfx::Pickup, 0.4f, 1.2f); }
}
} // namespace

// A ", "-separated item list as lines at most maxW px wide (font size `size`), the first starting with `prefix`; past
// maxLines the last line ends with "+N more" (#567).
std::vector<std::string> WrapItemList(const char* prefix, const std::string& list, int maxW, int size, int maxLines) {
    const auto more = [&](std::string line, int rest) { // drops entries off the end until "+N more" fits
        for (;;) {
            const std::string s = line + TextFormat("  +%d more", rest);
            const size_t cut = line.rfind(", ");
            if (MeasureText(s.c_str(), size) <= maxW || cut == std::string::npos) return s;
            line.resize(cut); ++rest;
        }
    };
    std::vector<std::string> entries;
    for (size_t a = 0; a <= list.size();) {
        size_t b = list.find(", ", a);
        if (b == std::string::npos) b = list.size();
        entries.push_back(list.substr(a, b - a));
        a = b + 2;
    }
    std::vector<std::string> lines;
    std::string cur = prefix;
    bool fresh = true; // nothing on `cur` but the prefix or indent
    for (size_t i = 0; i < entries.size(); ++i) {
        const std::string next = fresh ? cur + entries[i] : cur + ", " + entries[i];
        if (fresh || MeasureText(next.c_str(), size) <= maxW) { cur = next; fresh = false; continue; }
        if ((int)lines.size() + 1 == maxLines) { lines.push_back(more(cur, (int)(entries.size() - i))); return lines; } // full
        lines.push_back(cur + ",");
        cur = "    " + entries[i];
    }
    lines.push_back(cur);
    return lines;
}

// (#6513) The machine panel's box (as DrawRectangle takes it: x-8, y-6, w, h). First place wholly on screen and
// touching nothing: today's place, then the same x moved up, then mirrored left of the crosshair (each at today's y,
// then moved up). None fits: the on-screen one with the least overlap. Pure: unit-tested.
Rectangle MachineHud_PanelRect(float screenW, float screenH, float w, float h, const std::vector<Rectangle>& obstructions) {
    constexpr float kMargin = 8.0f;
    const auto overlap = [](const Rectangle& a, const Rectangle& b) {
        return a.x < b.x + b.width && b.x < a.x + a.width && a.y < b.y + b.height && b.y < a.y + a.height;
    };
    const auto area = [&](const Rectangle& p) {
        float total = 0.0f;
        for (const Rectangle& o : obstructions) {
            if (o.width <= 0 || o.height <= 0 || !overlap(p, o)) continue;
            total += (std::min(p.x + p.width, o.x + o.width) - std::max(p.x, o.x)) * (std::min(p.y + p.height, o.y + o.height) - std::max(p.y, o.y));
        }
        return total;
    };
    const auto onScreen = [&](const Rectangle& p) { return p.x >= kMargin && p.y >= kMargin && p.x + p.width <= screenW - kMargin && p.y + p.height <= screenH - kMargin; };
    const auto clampTo = [&](Rectangle p) { p.x = std::clamp(p.x, kMargin, std::max(kMargin, screenW - kMargin - p.width)); p.y = std::clamp(p.y, kMargin, std::max(kMargin, screenH - kMargin - p.height)); return p; };
    // Move up until clear of every obstruction that shares this x range; then clamp.
    const auto movedUp = [&](Rectangle p) {
        for (const Rectangle& o : obstructions) {
            if (o.width <= 0 || o.height <= 0) continue;
            if (p.x < o.x + o.width && o.x < p.x + p.width && o.y + o.height > p.y) p.y = std::min(p.y, o.y - kMargin - p.height);
        }
        return clampTo(p);
    };
    const Rectangle right{ screenW / 2 + 20 - 8, screenH / 2 + 40 - 6, w, h }; // text origin +20,+40, box at x-8, y-6
    const Rectangle left{ screenW / 2 - 20 - w, right.y, w, h }; // right edge at centre - 20
    for (const Rectangle& p : { right, movedUp(right), left, movedUp(left) })
        if (onScreen(p) && area(p) <= 0.0f) return p;
    Rectangle best = clampTo(right);
    for (const Rectangle& p : { clampTo(movedUp(right)), clampTo(left), clampTo(movedUp(left)) })
        if (area(p) < area(best)) best = p;
    return best;
}

Rectangle AnvilGridBlock(float screenW, float screenH, float panelW, Rectangle column) { // (#6513) the forge grid's rect when it falls back to the left edge, else empty: the anvil readout keeps off it while a session is shown
    const Rectangle grid = ForgeHud_PanelRect(screenW, screenH, panelW, (float)kForgeHudH, column, {});
    return grid.x <= kForgeHudEdge ? grid : Rectangle{};
}
// (#6513) The obstructions a machine panel must keep clear of: the toast's reserved place, the position caption,
// the minimap and a small square round the crosshair. The caption is last frame's (Machine_DrawHUD draws first); a
// zero rect is skipped, so the first frame is safe.
std::vector<Rectangle> MachineHud_Obstructions() {
    std::vector<Rectangle> obs;
    const Rectangle toast = GameUI_ToastReserveRect();
    if (toast.width > 0) obs.push_back(toast);
    // The caption is only drawn while the minimap is shown, and mapCaption is never cleared: gate on
    // Nav_MinimapShown() (as ForgePlay_Draw does) so a hidden minimap does not leave a stale caption.
    if (Nav_MinimapShown()) {
        const Rectangle caption = GameUI_MapCaptionRect();
        if (caption.width > 0) obs.push_back(caption);
    }
    const Rectangle minimap = Nav_MinimapRect();
    if (minimap.width > 0) obs.push_back(minimap);
    obs.push_back({ (float)GetScreenWidth() / 2 - 12, (float)GetScreenHeight() / 2 - 12, 24, 24 }); // the crosshair
    return obs;
}

void Machine_DrawHUD() {
    if (GameUI_ContainerOpen()) return; // the open screen watches its own machine
    if (farmAim.on) { // (#1085) farmland ground or a crop
        if (Planetoid* fb = Planetoid::find(farmAim.body)) Farm_DrawAimHUD(*fb, farmAim.local);
        return;
    }
    if (machineAim.part < 0) return;
    const auto panelBox = [&](float w, float h, Rectangle extra = {}) { // (#6513) measure first, then draw at the shared rect
        std::vector<Rectangle> obs = MachineHud_Obstructions();
        if (extra.width > 0) obs.push_back(extra); // (#6513) the forge grid's left fallback, while a session is shown
        return MachineHud_PanelRect((float)GetScreenWidth(), (float)GetScreenHeight(), w, h, obs);
    };
    if (machineAim.type == PartType::MbController) { // (#1429 PR 3)
        const Planetoid* cb = Planetoid::find(machineAim.body);
        const Plot* cp = cb && cb->plots ? cb->plots->byId(machineAim.plot) : nullptr;
        const MbDef* cd = cp && machineAim.part < (int)cp->parts.size() ? Multiblock_DefForController(cp->parts[machineAim.part]) : nullptr;
        const bool on = cp && std::binary_search(cp->formed.begin(), cp->formed.end(), machineAim.part);
        if (on || !cd) {
            const std::string altLine = TeamAltsForAim().empty() ? std::string() // (#5558)
                : AltLine(Factory::View(machineAim.body, machineAim.plot, machineAim.part).alt);
            const Rectangle box = panelBox(480, altLine.empty() ? 52 : 72);
            const int x = (int)box.x + 8, y = (int)box.y + 6;
            DrawRectangle(box.x, box.y, box.width, box.height, Fade(BLACK, 0.55f));
            if (!altLine.empty()) DrawText(altLine.c_str(), x, y + 44, 16, Color{ 150, 230, 170, 255 });
            // (#2224) A stretchable one says how far it is stretched: "3 of 6 layers".
            std::string layers;
            if (on && cd && cd->stretchLayer >= 0)
                layers = TextFormat(", %d of %d layers", Multiblock_CheckController(*cp, machineAim.part).stretch, cd->stretchMax);
            DrawText(TextFormat("%s controller: %s%s", cd ? cd->name.c_str() : "multiblock", on ? "formed" : "not formed", layers.c_str()), x, y, 20, SKYBLUE);
            DrawText(on ? "break a part of the structure to unform it" : "wrench + RMB to form the structure", x, y + 24, 16, RAYWHITE);
            return;
        }
        // (#1429 PR 5) Not formed: its first problem and the parts list, each part against what you carry.
        const MbResult r = Multiblock_CheckController(*cp, machineAim.part);
        const MbPlan plan = Multiblock_Plan(*cd, Multiblock_All(), r);
        constexpr int kRows = 6;
        const int rows = std::min((int)plan.need.size(), kRows) + ((int)plan.need.size() > kRows ? 1 : 0);
        const Rectangle box = panelBox(460, 72 + rows * 20 + 22);
        const int x = (int)box.x + 8, y = (int)box.y + 6;
        DrawRectangle(box.x, box.y, box.width, box.height, Fade(BLACK, 0.55f));
        DrawText(TextFormat("%s controller: not formed", cd->name.c_str()), x, y, 20, SKYBLUE);
        DrawText(r.problem.c_str(), x, y + 24, 16, Color{ 255, 190, 110, 255 });
        int ly = y + 48, shown = 0;
        DrawText(plan.need.empty() ? "every part is in place" : "parts still to place:", x, ly, 16, Fade(RAYWHITE, 0.8f));
        ly += 20;
        ++partsHudDraws; partsHudKinds = std::min((int)plan.need.size(), kRows);
        for (const auto& kv : plan.need) {
            if (shown++ == kRows) { DrawText(TextFormat("  and %d more kinds", (int)plan.need.size() - kRows), x, ly, 16, Fade(RAYWHITE, 0.7f)); ly += 20; break; }
            const ItemDef* d = itemDB.find(kv.first);
            const int have = (int)inventory.count(kv.first);
            DrawText(TextFormat("  %d  %s", kv.second, d ? d->name.c_str() : kv.first.c_str()), x, ly, 16, RAYWHITE);
            DrawText(TextFormat("have %d", have), x + 330, ly, 16, have >= kv.second ? Ui().good : Color{ 255, 190, 110, 255 });
            ly += 20;
        }
        const std::string useKey = PlayerInput_KeyName(PlayerInput_Binding(Act::Use)); // a copy: the names share one buffer
        DrawText(TextFormat("%s: ghost on/off   %s: craft missing   wrench + RMB: form", useKey.c_str(), PlayerInput_KeyName(PlayerInput_Binding(Act::Insert))), x, ly + 4, 16, Fade(RAYWHITE, 0.85f));
        return;
    }
    if (machineAim.type == PartType::Lever) { // (#1641 slice 2c)
        const Rectangle box = panelBox(300, 52);
        const int x = (int)box.x + 8, y = (int)box.y + 6;
        DrawRectangle(box.x, box.y, box.width, box.height, Fade(BLACK, 0.55f));
        DrawText("lever", x, y, 20, SKYBLUE);
        DrawText("RMB / E to pull it", x, y + 24, 16, RAYWHITE);
        return;
    }
    if (machineAim.type == PartType::RuinCache) { // (#2072)
        Planetoid* cb = Planetoid::find(machineAim.body);
        Plot* cp = cb && cb->plots ? cb->plots->byId(machineAim.plot) : nullptr;
        if (!cp || machineAim.part >= (int)cp->parts.size()) return;
        const Part& q = cp->parts[machineAim.part];
        const std::string missing = CacheMissing(*cb, *cp, machineAim.part, inventory);
        const std::string what = CacheOpened(q) ? "opened: empty" : !missing.empty() ? missing
                                                : CacheReadyText(*cb, *cp, machineAim.part, inventory); // (#3669) what the hold spends
        // A power need is long ("... (a battery bank or a cable); or ..."): each other opener and then a parenthesis on a
        // line of its own, and the panel kept on screen (at 960 px it ran off the right edge).
        std::vector<std::string> lines;
        for (size_t from = 0; from < what.size();) {
            const size_t semi = std::min(what.find("; ", from), what.size());
            const std::string piece = what.substr(from, semi - from);
            if (const size_t paren = piece.find(" ("); paren != std::string::npos) lines.insert(lines.end(), { piece.substr(0, paren), piece.substr(paren + 1) });
            else lines.push_back(piece);
            from = semi + 2;
        }
        int w = std::max(300, MeasureText(CacheKindName(CacheKindOf(q)), 20));
        for (const std::string& l : lines) w = std::max(w, MeasureText(l.c_str(), 16));
        const int y = GetScreenHeight() / 2 + 40, h = 32 + 20 * (int)lines.size();
        // Clear of the minimap too: at 960x540 the panel's rows are the minimap's and it covered the line's end.
        const Rectangle mm = Nav_MinimapRect();
        const bool besideMap = mm.width > 0.0f && y - 6 < mm.y + mm.height && y - 6 + h > mm.y;
        const int right = besideMap ? (int)mm.x - 8 : GetScreenWidth() - 8; // the panel's right edge, px
        const int x = std::max(8, std::min(GetScreenWidth() / 2 + 20, right - w - 8));
        DrawRectangle(x - 8, y - 6, w + 16, h, Fade(BLACK, 0.55f));
        DrawText(CacheKindName(CacheKindOf(q)), x, y, 20, SKYBLUE);
        for (size_t i = 0; i < lines.size(); ++i) DrawText(lines[i].c_str(), x, y + 24 + 20 * (int)i, 16, RAYWHITE);
        return;
    }
    if (machineAim.type == PartType::Gate) { // (#1641) a vault door
        const Rectangle box = panelBox(340, 52);
        const int x = (int)box.x + 8, y = (int)box.y + 6;
        DrawRectangle(box.x, box.y, box.width, box.height, Fade(BLACK, 0.55f));
        DrawText("vault door: locked", x, y, 20, SKYBLUE);
        DrawText(inventory.count("dungeon_key") > 0 ? "RMB / E to unlock with your dungeon key" : "it needs a dungeon key", x, y + 24, 16, RAYWHITE);
        return;
    }
    if (machineAim.type == PartType::HandPump) {
        const bool pumping = GetTime() - handPumpAt < 0.15; // worked this frame or the last few (#571)
        const Rectangle box = panelBox(380, pumping ? 76 : 52);
        const int x = (int)box.x + 8, y = (int)box.y + 6;
        DrawRectangle(box.x, box.y, box.width, box.height, Fade(BLACK, 0.55f));
        DrawText(pumping ? "hand pump: PUMPING" : "hand pump", x, y, 20, pumping ? Color{ 120, 200, 255, 255 } : SKYBLUE);
        DrawText(TextFormat("hold RMB to pump %.0f L/s into its pipes", kHandPumpRate * 1000.0f), x, y + 24, 16, RAYWHITE);
        if (pumping) { // a bar that runs with each stroke (a stroke a second) and the litres sent this go
            const float stroke = (float)fmod(GetTime(), 1.0);
            DrawRectangle(x, y + 48, 160, 10, Fade(RAYWHITE, 0.2f));
            DrawRectangle(x, y + 48, (int)(160 * (stroke < 0.5f ? stroke * 2.0f : 2.0f - stroke * 2.0f)), 10, Color{ 90, 170, 255, 255 });
            DrawText(TextFormat("%.0f L this go", handPumpLitres), x + 172, y + 45, 16, RAYWHITE); // (none flows with no water under it)
        }
        return;
    }
    if (IsRotationPart(machineAim.type) && !IsMachine(machineAim.type)) { // (#1269) a shaft line: its speed and its network's load
        const RotationView rv = Factory::RotationLookAt(machineAim.body, machineAim.plot, machineAim.part);
        const bool crank = machineAim.type == PartType::HandCrank;
        const bool limited = rv.valid && rv.limit[0]; // (#5636)
        Planetoid* aimBody = Planetoid::find(machineAim.body); // (#5636) wood, iron or steel
        const Plot* aimPlot = aimBody && aimBody->plots ? aimBody->plots->byId(machineAim.plot) : nullptr;
        const Part* aimed = aimPlot && machineAim.part < (int)aimPlot->parts.size() ? &aimPlot->parts[machineAim.part] : nullptr;
        const char* water = machineAim.type == PartType::WaterWheel && aimPlot && rv.rpm == 0.0f ? RotationSources_WheelHint(*aimBody, *aimPlot, machineAim.part) : nullptr; // (#6008)
        const Rectangle box = panelBox(420, (crank ? 100 : 76) + (limited ? 20 : 0) + (water ? 20 : 0));
        const int x = (int)box.x + 8, y = (int)box.y + 6;
        DrawRectangle(box.x, box.y, box.width, box.height, Fade(BLACK, 0.55f));
        DrawText(aimed && IsMetalPart(*aimed) ? TextFormat("%s %s", IsSteelPart(*aimed) ? "steel" : "iron", PartName(machineAim.type)) : PartName(machineAim.type), x, y, 20, SKYBLUE);
        if (!rv.valid) { DrawText("...", x, y + 24, 16, RAYWHITE); return; }
        const Color amber = { 255, 190, 70, 255 };
        if (rv.jam[0]) DrawText(TextFormat("jammed: %s", rv.jam), x, y + 24, 16, Color{ 255, 110, 90, 255 });
        else DrawText(TextFormat("%.1f RPM  (%s)", fabsf(rv.rpm), rv.status), x, y + 24, 16, RAYWHITE);
        if (rv.demand > 0 || rv.capacity > 0)
            DrawText(TextFormat("stress %d%% - running at %d%%  (%d / %d SU)", rv.stressPercent, rv.speedPercent, rv.demand, rv.capacity), x, y + 44, 16, rv.stressPercent > 100 ? amber : RAYWHITE);
        else DrawText("no load", x, y + 44, 16, RAYWHITE);
        if (limited) DrawText(TextFormat("speed limit: %s", rv.limit), x, y + 64, 16, amber);
        if (water) DrawText(water, x, y + (limited ? 84 : 64), 16, amber);
        if (crank) DrawText(GetTime() - crankAt < 0.2 ? "turning" : "hold RMB to turn it", x, y + (limited ? 88 : 68), 16, GetTime() - crankAt < 0.2 ? Color{ 120, 200, 255, 255 } : RAYWHITE);
        return;
    }
    if (machineAim.type == PartType::Cable) { // its power network (#570): what feeds it and what flowed in the last tick
        const CableView cv = Factory::Cable(machineAim.body, machineAim.plot, machineAim.cell);
        const Rectangle box = panelBox(400, 76);
        const int x = (int)box.x + 8, y = (int)box.y + 6;
        DrawRectangle(box.x, box.y, box.width, box.height, Fade(BLACK, 0.55f));
        DrawText("cable", x, y, 20, SKYBLUE);
        if (!cv.valid) { DrawText("...", x, y + 24, 16, RAYWHITE); return; }
        if (cv.voltage <= 0) { DrawText("no power: nothing feeds this cable", x, y + 24, 16, Fade(RAYWHITE, 0.75f)); return; }
        DrawText(TextFormat("%d V network: %d generator%s, %d machine%s, %d batter%s", cv.voltage, cv.generators, cv.generators == 1 ? "" : "s",
                            cv.consumers, cv.consumers == 1 ? "" : "s", cv.batteries, cv.batteries == 1 ? "y" : "ies"), x, y + 24, 16, RAYWHITE);
        const float frac = cv.demand > 0.0f ? std::min(1.0f, cv.supply / cv.demand) : (cv.supply > 0.0f ? 1.0f : 0.0f);
        DrawRectangle(x, y + 48, 160, 10, Fade(RAYWHITE, 0.2f));
        DrawRectangle(x, y + 48, (int)(160 * frac), 10, cv.supply + 0.01f >= cv.demand ? Color{ 250, 210, 70, 255 } : ORANGE);
        DrawText(TextFormat("%.0f EU/t supplied, %.0f wanted", cv.supply, cv.demand), x + 172, y + 45, 16, RAYWHITE);
        return;
    }
    const MachineView v = Factory::View(machineAim.body, machineAim.plot, machineAim.part);
    const bool chest = machineAim.type == PartType::Chest;
    const int w = 420;
    // The item lists ("coal x3200, stone x40, ...", totals per item) wrap inside the panel; past kMaxLines the rest is
    // counted (#567: a full chest ran off the screen).
    const bool holdsItems = PartHoldsItems(machineAim.type); // (#6478) drives, bed and hatches have no slots: no in:/out:
    const std::vector<std::string> in = holdsItems ? WrapItemList(chest ? "holds: " : "in: ", v.input, w - 16, 16, 4) : std::vector<std::string>{};
    const std::vector<std::string> out = holdsItems && !chest ? WrapItemList("out: ", v.output, w - 16, 16, 2) : std::vector<std::string>{};
    drewItemLines = !in.empty() || !out.empty(); // (#6478 tests)
    const std::string runLine = !Alchemy_IsRunPart(machineAim.type) ? std::string() : !v.runLine.empty() ? v.runLine : Alchemy_PanelLine(machineAim.body, machineAim.plot, machineAim.part); // (#1254; a client has the host's, #1401)
    // (#2072) its alternate recipe, when the team has any for it (E cycles them)
    std::string altLine;
    if (!v.alt.empty() || !TeamAltsFor(machineAim.type).empty()) altLine = AltLine(v.alt);
    // (#2071) a drill: what is left of the deposit it works
    const std::string depLine = v.depositLeft >= 0 ? TextFormat("deposit: %lld units left", v.depositLeft) : "";
    // The anvil's key hint is wider than the panel: wrapped, so the forge panel can keep off the whole readout.
    const bool anvil = machineAim.type == PartType::Anvil;
    const std::vector<std::string> hint = !anvil ? std::vector<std::string>{} : ForgeHud_Wrap(BuildTool_IsHammer(terrainTool.heldTool) ? "RMB hammers (a head: your own strokes)   O take the finished piece" : "RMB puts the held metal on   RMB empty-handed takes it off   a hammer in hand to forge" /* (#1613) */, w - 16, [](const std::string& t) { return MeasureText(t.c_str(), 16); });
    const int lines = (int)(in.size() + out.size()) + (runLine.empty() ? 0 : 1) + (altLine.empty() ? 0 : 1) + (depLine.empty() ? 0 : 1) + (anvil ? (int)hint.size() - 1 : 0);
    std::string bearingRpm, bearingSlowed; // (#5711) bearing only, while turning; each field drawn on its own row
    bool hasBearing = false;
    if (machineAim.type == PartType::Bearing && v.rotation) {
        if (Planetoid* bb = Planetoid::find(machineAim.body)) {
            if (const Contraption* record = Contraption_Find(bb->netId, machineAim.plot, machineAim.part);
                record && record->state == kContraptionTurning) {
                const Rotation::BearingLines r = Rotation::BearingReadout((int)(fabsf(v.rpm) * 1000.0f + 0.5f), record->rate, record->budgetHeld != 0, v.stressPercent > 100);
                bearingRpm = r.rpm;
                bearingSlowed = r.slowed;
                hasBearing = true;
            }
        }
        lastBearingLine = hasBearing ? bearingRpm : std::string();
        lastBearingSlowed = hasBearing ? bearingSlowed : std::string();
    }
    const int bearingH = hasBearing ? 22 * (1 + (!bearingSlowed.empty() ? 1 : 0)) : 0; // (#5711) one 22 px row per drawn line
    // (#5966) why an alternator gives nothing on a slow line (from the view's speed and limit, so a joined player has it)
    const std::string slowHint = v.rotation && machineAim.type == PartType::Alternator && !v.rotJam[0] ? Rotation::SlowHint(Rotation::kAlternator.minRpm, (int)v.rpm, v.rotLimit) : std::string();
    std::string note; // (#1271 L6b) recipes of this machine the research has not unlocked, and what unlocks them
    { static PartType noteFor = PartType::Count; static std::string cached; static double noteAt = -10.0;
      if (noteFor != machineAim.type || GetTime() - noteAt > 1.0) { cached = ResearchGate_MachineLockNote(machineAim.type); noteFor = machineAim.type; noteAt = GetTime(); }
      note = cached; }
    const int totalH = 72 + 20 * lines + (v.rotation ? 22 : 0) + bearingH + (v.rotation && v.rotLimit[0] ? 22 : 0) + (slowHint.empty() ? 0 : 22) + (note.empty() ? 0 : 22);
    Rectangle gridBlock{}; // (#6513) the forge grid's left fallback, while a session is shown: the readout keeps off it
    if (anvil) {
        Factory::ForgeSessionView fv;
        if (Factory::ForgeSession(machineAim.body, machineAim.plot, machineAim.part, fv) && fv.pattern) {
            const int cap = std::min(fv.anvilCap, Factory::SmithingSkillCap());
            const int q = Forge_Quality(fv.state, *fv.pattern, fv.anvilCap, Factory::SmithingSkillCap());
            const std::string title = std::string("Forging: ") + fv.pattern->id;
            const std::string quality = TextFormat("now %d%% %s (cap %d%%)", q, Forge_Grade(q), cap);
            const int panelW = ForgeHud_PanelWidth(std::max(MeasureText(title.c_str(), 16), MeasureText(quality.c_str(), 16)));
            Rectangle column{};
            if (Nav_MinimapShown()) column = ForgeHud_Union(Nav_MinimapRect(), GameUI_MapCaptionRect());
            const Rectangle grid = AnvilGridBlock((float)GetScreenWidth(), (float)GetScreenHeight(), (float)panelW, column);
            if (grid.width > 0) gridBlock = grid;
        }
    }
    const Rectangle box = panelBox(w, totalH, gridBlock); // (#6513) the whole readout, every extra row included
    const int x = (int)box.x + 8, y = (int)box.y + 6;
    float bottom = (float)(y + 66 + 20 * lines); // of the whole readout
    DrawRectangle(box.x, box.y, box.width, 72 + 20 * lines, Fade(BLACK, 0.55f));
    DrawText(TextFormat("%s: %s", PartName(machineAim.type), hasBearing ? "turning" : (v.valid ? MachineStatusName(v.status) : "...")), x, y, 20, SKYBLUE);
    if (v.duration > 0) {
        DrawRectangle(x, y + 26, 300, 8, Fade(RAYWHITE, 0.2f));
        DrawRectangle(x, y + 26, 300 * v.progress / v.duration, 8, ORANGE);
    }
    int ty = y + 40;
    if (v.rotation) { // (#1269) the shaft it runs on
        DrawRectangle(x - 8, y + 66 + 20 * lines, w, 22, Fade(BLACK, 0.55f));
        bottom += 22;
        DrawText(TextFormat("%.1f RPM (%s), stress %d%% - running at %d%%", v.rpm, v.rotStatus, v.stressPercent, v.speedPercent), x, y + 68 + 20 * lines, 16,
                 v.stressPercent > 100 ? Color{ 255, 190, 70, 255 } : RAYWHITE);
        if (hasBearing) {
            DrawRectangle(x - 8, y + 88 + 20 * lines, w, 22, Fade(BLACK, 0.55f));
            bottom += 22;
            DrawText(bearingRpm.c_str(), x, y + 90 + 20 * lines, 16, RAYWHITE);
            if (!bearingSlowed.empty()) { // (#5711) the slowed line on its own row, so both fit the panel
                DrawRectangle(x - 8, y + 110 + 20 * lines, w, 22, Fade(BLACK, 0.55f));
                bottom += 22;
                DrawText(bearingSlowed.c_str(), x, y + 112 + 20 * lines, 16, Color{ 255, 190, 70, 255 });
            }
        }
        if (v.rotLimit[0]) { // (#5636)
            DrawRectangle(x - 8, y + 88 + bearingH + 20 * lines, w, 22, Fade(BLACK, 0.55f));
            bottom += 22;
            DrawText(TextFormat("speed limit: %s", v.rotLimit), x, y + 90 + bearingH + 20 * lines, 16, Color{ 255, 190, 70, 255 });
        }
        if (!slowHint.empty()) {
            const int hy = y + 88 + bearingH + (v.rotLimit[0] ? 22 : 0) + 20 * lines;
            DrawRectangle(x - 8, hy, w, 22, Fade(BLACK, 0.55f));
            bottom += 22;
            DrawText(slowHint.c_str(), x, hy + 2, 16, Color{ 255, 190, 70, 255 });
        }
    }
    { // (#1271 L6b) the note measured above
        if (!note.empty()) {
            const int ny = y + 66 + 20 * lines + (v.rotation ? 22 : 0) + bearingH + (v.rotation && v.rotLimit[0] ? 22 : 0) + (slowHint.empty() ? 0 : 22);
            DrawRectangle(x - 8, ny - 2, w, 22, Fade(BLACK, 0.55f));
            bottom += 22;
            DrawText(note.c_str(), x, ny, 16, Color{ 255, 190, 70, 255 });
        }
    }
    for (const std::string& l : in) { DrawText(l.c_str(), x, ty, 16, RAYWHITE); ty += 20; }
    for (const std::string& l : out) { DrawText(l.c_str(), x, ty, 16, RAYWHITE); ty += 20; }
    if (!runLine.empty()) { DrawText(runLine.c_str(), x, ty, 16, runLine.find("refused") != std::string::npos ? Color{ 255, 150, 110, 255 } : Color{ 205, 190, 255, 255 }); ty += 20; }
    if (!altLine.empty()) { DrawText(altLine.c_str(), x, ty, 16, Color{ 150, 230, 170, 255 }); ty += 20; }
    if (!depLine.empty()) { DrawText(depLine.c_str(), x, ty, 16, v.depositLeft > 0 ? Color{ 210, 200, 150, 255 } : Color{ 255, 150, 110, 255 }); ty += 20; }
    if (v.energyMax > 0) DrawText(TextFormat("charge %d / %d EU", v.energy, v.energyMax), x, ty, 16, YELLOW);
    else if (anvil) { for (const std::string& l : hint) { DrawText(l.c_str(), x, ty, 16, Fade(RAYWHITE, 0.7f)); ty += 20; } }
    else if (!holdsItems) { // (#6478) only the key that does something on this part (I/O and container RMB do nothing)
        const char* noItems = machineAim.type == PartType::Bed ? "RMB: set your spawn here"
            : IsHatchType(machineAim.type) ? "RMB / E: open or shut"
            : IsContraptionDrive(machineAim.type) ? "RMB / E: assemble or release" : "";
        if (noItems[0]) DrawText(noItems, x, ty, 16, Fade(RAYWHITE, 0.7f));
    }
    else DrawText(chest ? "RMB open   I put items in   O take all" : "RMB open   I put items in   O take the output", x, ty, 16, Fade(RAYWHITE, 0.7f));
    if (anvil) ForgePlay_Draw(machineAim.body, machineAim.plot, machineAim.part, Rectangle{ box.x, box.y, (float)w, bottom - box.y }); // (#1613 slice 3) its forge grid, with a session; (#6513) the moved readout
}

// The world is going (#902): the aim points into its bodies and plots.
void BuildTool_ForgetWorld() { aim = {}; decorHold = {}; BeltTool_ForgetWorld(); }

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
// (#5373) The hammer gate reads the anvil's job, not its output list ("-" when empty): an empty anvil or a finished piece
// costs the hammer nothing, and the metal on it asks for its tier.
TEST(AnvilHammer, TheGateReadsTheJobNotTheOutputList) {
    UnitTest::EnsureItemDB(); ASSERT_TRUE(Composed_Load());
    const InvSlot was = inventory.grid()[0];
    const std::string held = terrainTool.heldTool; const bool creative = terrainTool.creative;
    const std::string stone = Composed_MakeData("stone");
    inventory.grid()[0] = InvSlot{ "tool_hammer", 100 }; inventory.grid()[0].data = stone;
    terrainTool.heldTool = "tool_hammer"; terrainTool.creative = false;
    Factory::SetRemote(true); // the anvil's view as a joined client gets it (no sim needed)
    MachineView v; v.valid = true; v.input = "-"; v.output = "-";
    v.inSlots = { { "", 0 } }; v.inData = { "" };
    auto strike = [&] { Factory::SetRemoteView({ 5373, 1, 0 }, v); return BuildTool_StrikeAnvil(5373, 1, 0); };
    EXPECT_EQ(strike(), AnvilStrike::Ok);
    EXPECT_EQ(inventory.grid()[0].data, stone) << "an empty anvil: no job, no wear";
    v.output = "iron_ingot x1"; v.outSlots = { { "iron_ingot", 1 } };
    EXPECT_EQ(strike(), AnvilStrike::Ok);
    EXPECT_EQ(inventory.grid()[0].data, stone) << "a finished piece waiting is not a job";
    v.output = "-"; v.outSlots = {}; v.inSlots = { { "steel_ingot", 1 } };
    EXPECT_EQ(strike(), AnvilStrike::TooWeak) << "a stone hammer on steel";
    EXPECT_EQ(inventory.grid()[0].data, stone);
    Factory::SetRemote(false);
    inventory.grid()[0] = was; terrainTool.heldTool = held; terrainTool.creative = creative;
}
// (#6513) The panel's place: on screen, clear of the toast reserve, the caption, the minimap and the crosshair, at
// both window sizes, for every branch's size (tallest: the not-formed controller list) and for moved toasts/captions.
// The reserve is modelled here as the pure function sees it: one line high, half the screen wide, at the anchor.
namespace {
bool PanelClear(const Rectangle& p, const std::vector<Rectangle>& obs, float sw, float sh) {
    if (p.x < 8 || p.y < 8 || p.x + p.width > sw - 8 || p.y + p.height > sh - 8) return false;
    for (const Rectangle& o : obs)
        if (o.width > 0 && o.height > 0 && p.x < o.x + o.width && o.x < p.x + p.width && p.y < o.y + o.height && o.y < p.y + p.height) return false;
    return true;
}
Rectangle CrosshairSq(float sw, float sh) { return { sw / 2 - 12, sh / 2 - 12, 24, 24 }; }
Rectangle ToastReserve(float sw, float sh, float ax, float ay, int fs) { return ToastReserveRectFor(sw, sh, ax, ay, fs, 0.0f); } // no toast up: fs = 20 * HudScale: 12 at 0.6, 40 at 2.0
}
TEST(MachinePanel, ThePanelStaysClearAtBothSizes) {
    const std::vector<std::pair<float, float>> sizes = { { 480, 52 }, { 480, 72 }, { 460, 72 + 6 * 20 + 22 }, { 300, 52 }, { 340, 52 }, { 380, 76 }, { 420, 140 }, { 400, 76 }, { 420, 160 } }; // every branch, tallest first
    for (const Vector2 s : { Vector2{ 960, 540 }, Vector2{ 1920, 1080 } }) {
        const Rectangle caption{ s.x - 240, 384, 220, 60 }; // the position caption at its default place (top right)
        const Rectangle minimap{ s.x - 210, 112, 190, 356 };
        for (const int fs : { 12, 40 }) {
            const std::vector<Rectangle> obs = { ToastReserve(s.x, s.y, 0.5f, 0.70f, fs), caption, minimap, CrosshairSq(s.x, s.y) };
            for (const auto& [w, h] : sizes) EXPECT_TRUE(PanelClear(MachineHud_PanelRect(s.x, s.y, w, h, obs), obs, s.x, s.y)) << s.x << "x" << s.y << " " << w << "x" << h << " fs " << fs;
        }
        // Moved: toast to the middle and to the top, caption moved down the right edge.
        for (const Rectangle t : { ToastReserve(s.x, s.y, 0.5f, 0.5f, 20), ToastReserve(s.x, s.y, 0.5f, 0.05f, 20) })
            for (const auto& [w, h] : sizes) {
                const std::vector<Rectangle> obs = { t, CrosshairSq(s.x, s.y) };
                EXPECT_TRUE(PanelClear(MachineHud_PanelRect(s.x, s.y, w, h, obs), obs, s.x, s.y)) << "toast moved " << w << "x" << h;
            }
        const std::vector<Rectangle> moved = { ToastReserve(s.x, s.y, 0.5f, 0.70f, 20), Rectangle{ s.x - 240, 300, 220, 60 }, CrosshairSq(s.x, s.y) };
        for (const auto& [w, h] : sizes) EXPECT_TRUE(PanelClear(MachineHud_PanelRect(s.x, s.y, w, h, moved), moved, s.x, s.y)) << "caption moved " << w << "x" << h;
    }
}
TEST(MachinePanel, TheAnvilReadoutNeverHidesTheForgeGrid) { // (#6513) tall readout + session: the grid falls left, the readout keeps off it
    const auto overlaps = [](const Rectangle& a, const Rectangle& b) { return a.x < b.x + b.width && b.x < a.x + a.width && a.y < b.y + b.height && b.y < a.y + a.height; };
    for (const Vector2 s : { Vector2{ 960, 540 }, Vector2{ 1920, 1080 } }) {
        const Rectangle minimap{ s.x - 210, 112, 190, 356 };
        const Rectangle caption{ s.x - 240, 384, 220, 60 };
        const Rectangle column = ForgeHud_Union(minimap, caption);
        for (int h = 112; h <= 252; h += 20) {
            std::vector<Rectangle> obs = { ToastReserve(s.x, s.y, 0.5f, 0.70f, 20), caption, minimap, CrosshairSq(s.x, s.y) };
            const Rectangle block = AnvilGridBlock(s.x, s.y, (float)kForgeHudMinW, column);
            if (block.width > 0) obs.push_back(block);
            const Rectangle readout = MachineHud_PanelRect(s.x, s.y, 420, (float)h, obs);
            const Rectangle grid = ForgeHud_PanelRect(s.x, s.y, (float)kForgeHudMinW, (float)kForgeHudH, column, readout);
            EXPECT_FALSE(overlaps(readout, grid)) << s.x << "x" << s.y << " h " << h;
            // The price at 960x540: no free place, so the readout takes the least overlap over the top of the
            // minimap; the crosshair, caption and toast place stay clear, and at 1920x1080 so does the minimap.
            EXPECT_FALSE(overlaps(readout, CrosshairSq(s.x, s.y))) << "crosshair " << s.x << " h " << h;
            EXPECT_FALSE(overlaps(readout, caption)) << "caption " << s.x << " h " << h;
            EXPECT_FALSE(overlaps(readout, ToastReserve(s.x, s.y, 0.5f, 0.70f, 20))) << "toast " << s.x << " h " << h;
            if (s.x == 1920) EXPECT_FALSE(overlaps(readout, minimap)) << "minimap 1920 h " << h;
            EXPECT_GE(readout.x, 0); EXPECT_GE(readout.y, 0);
            EXPECT_LE(readout.x + readout.width, s.x); EXPECT_LE(readout.y + readout.height, s.y);
            EXPECT_GE(grid.x, 0); EXPECT_GE(grid.y, 0);
            EXPECT_LE(grid.x + grid.width, s.x); EXPECT_LE(grid.y + grid.height, s.y);
        }
    }
}
TEST(MachinePanel, ThePanelDoesNotHopWhenTheToastComesAndGoes) { // the reserve is always there: same input, same rect
    // The reserve width is max(half the screen, the toast text), via the production ToastReserveRectFor:
    // no toast and a toast narrower than half the screen give the same reserve, so the panel stays
    // put; a wider toast widens the reserve and the panel still clears it.
    const std::vector<Rectangle> downObs = { ToastReserveRectFor(960, 540, 0.5f, 0.70f, 20, 0.0f), CrosshairSq(960, 540) };
    const Rectangle down = MachineHud_PanelRect(960, 540, 420, 112, downObs); // no toast up: the reserve alone
    EXPECT_TRUE(down.y + down.height <= 378); // above the reserve, not on the panel's old place
    const Rectangle narrowReserve = ToastReserveRectFor(960, 540, 0.5f, 0.70f, 20, 300.0f); // toast up, narrower than half
    EXPECT_EQ(narrowReserve.x, downObs[0].x); EXPECT_EQ(narrowReserve.width, downObs[0].width);
    const std::vector<Rectangle> narrowObs = { narrowReserve, CrosshairSq(960, 540) };
    EXPECT_EQ(MachineHud_PanelRect(960, 540, 420, 112, narrowObs).x, down.x);
    EXPECT_EQ(MachineHud_PanelRect(960, 540, 420, 112, narrowObs).y, down.y);
    const Rectangle wideReserve = ToastReserveRectFor(960, 540, 0.5f, 0.70f, 20, 700.0f); // toast up, wider than half
    EXPECT_EQ(wideReserve.width, 700.0f); EXPECT_EQ(wideReserve.x + wideReserve.width / 2, 480.0f); // wider, still centred
    const std::vector<Rectangle> wideObs = { wideReserve, CrosshairSq(960, 540) };
    EXPECT_TRUE(PanelClear(MachineHud_PanelRect(960, 540, 420, 112, wideObs), wideObs, 960, 540));
}
TEST(MachinePanel, TheFallbackPicksTheLeastOverlapOnScreen) { // a set that really can't fit: still on screen, least overlap
    const std::vector<Rectangle> obs = { Rectangle{ 0, 0, 960, 540 }, CrosshairSq(960, 540) }; // everything blocked
    const Rectangle p = MachineHud_PanelRect(960, 540, 460, 242, obs);
    EXPECT_GE(p.x, 8); EXPECT_GE(p.y, 8); EXPECT_LE(p.x + p.width, 952); EXPECT_LE(p.y + p.height, 532);
}

// (#6478) The common panel's item lines show only for parts the factory gives slots: every IsMachine type, and none of
// the other types reaching the panel (contraption drives via IsContraptionDrive, bed, hatches).
TEST(MachinePanel, HoldsItemsOnlyForMachinesReachingThePanel) {
    for (int t = 0; t < (int)PartType::Count; ++t)
        EXPECT_EQ(PartHoldsItems((PartType)t), IsMachine((PartType)t)) << PartName((PartType)t);
    const PartType noSlots[] = { PartType::Bed, PartType::Hatch, PartType::Airlock, PartType::Piston, PartType::Bearing, PartType::GantryCarriage };
    for (const PartType t : noSlots) {
        EXPECT_FALSE(IsMachine(t)) << PartName(t);
        EXPECT_FALSE(PartHoldsItems(t)) << PartName(t);
    }
    EXPECT_TRUE(PartHoldsItems(PartType::Chest));
    EXPECT_TRUE(PartHoldsItems(PartType::Anvil));
}
// (#3289) The build keys on free decor: camera-relative nudges, 15 / 1 degree turns, carry into cells, yaw wrap.
TEST(BuildDecor, KeysToFreeTransform) {
    PlayerInput in;
    in.press(Act::NudgeRight); in.press(Act::Rotate);
    DecorDelta d = BuildTool_DecorKeys(in, Int3{ 0, 0, 1 });
    EXPECT_EQ(d.dx, 2); EXPECT_EQ(d.dz, 0); EXPECT_EQ(d.dyaw, 150);
    in = PlayerInput{};
    in.hold(Act::Sprint); in.press(Act::NudgeForward); in.press(Act::NudgeRight); in.press(Act::Flip);
    d = BuildTool_DecorKeys(in, Int3{ 1, 0, 0 });
    EXPECT_EQ(d.dx, 1); EXPECT_EQ(d.dz, -1); EXPECT_EQ(d.dyaw, -10);
    const DecorPose p = BuildTool_DecorNudge({ 4, 2, 4 }, FreeXform{ 15, 0, 3590 }, DecorDelta{ 2, -1, 20 });
    EXPECT_EQ(p.cell.x, 5); EXPECT_EQ(p.cell.y, 2); EXPECT_EQ(p.cell.z, 3);
    EXPECT_EQ((int)p.x.ox, 1); EXPECT_EQ((int)p.x.oz, 15); EXPECT_EQ((int)p.x.yaw10, 10);
    const DecorPose q = BuildTool_DecorNudge({ 0, 0, 0 }, FreeXform{ 0, 0, 0 }, DecorDelta{ -33, 32, -150 });
    EXPECT_EQ(q.cell.x, -3); EXPECT_EQ(q.cell.z, 2);
    EXPECT_EQ((int)q.x.ox, 15); EXPECT_EQ((int)q.x.oz, 0); EXPECT_EQ((int)q.x.yaw10, 3450);
    EXPECT_EQ(PlayerInput_DefaultBinding(Act::NudgeLeft), KEY_LEFT);
    EXPECT_EQ(PlayerInput_DefaultBinding(Act::NudgeRight), KEY_RIGHT);
    EXPECT_EQ(PlayerInput_DefaultBinding(Act::NudgeForward), KEY_UP);
    EXPECT_EQ(PlayerInput_DefaultBinding(Act::NudgeBack), KEY_DOWN);
}
// (#3289) A turned one-cell part's origin is not its cell: the transform lands on the part placed, not on the neighbour.
TEST(BuildDecor, PlacedTransformGoesToThePartInEveryFacing) {
    int o = 0, offOrigin = 0;
    for (int k = 0; k < 4; ++k, o = RotateOrientation(o, 1)) {
        PlotSet set;
        Plot* plot = set.createAt(1, Vector3{ 0, 100, 0 });
        ASSERT_NE(plot, nullptr);
        const Int3 cell{ 4, 0, 4 };
        Part seat{ PartType::Seat, { 0, 0, 0 }, (uint8_t)o };
        seat.origin = Plot::SingleCellOrigin(seat, cell);
        int neighbour = -1;
        if (!(seat.origin == cell)) { neighbour = plot->place({ PartType::Table, seat.origin, 0 }); ASSERT_GE(neighbour, 0); ++offOrigin; }
        const int at = plot->place(seat);
        ASSERT_GE(at, 0);
        ASSERT_TRUE(BuildTool_SetPlacedFree(*plot, seat, FreeXform{ 3, 5, 450 }));
        FreeXform x{};
        ASSERT_TRUE(plot->freeXform(at, x)) << "facing " << k;
        EXPECT_EQ((int)x.ox, 3); EXPECT_EQ((int)x.oz, 5); EXPECT_EQ((int)x.yaw10, 450);
        if (neighbour >= 0) EXPECT_FALSE(plot->freeXform(neighbour, x)) << "facing " << k;
    }
    EXPECT_EQ(offOrigin, 3);
}
// (#3289) An item nudged out of the aimed cell stays the keys' target until the view moves or it is gone.
TEST(BuildDecor, MovedItemStaysHeldWhileTheViewStaysPut) {
    PlotSet set;
    Plot* plot = set.createAt(1, Vector3{ 0, 100, 0 });
    ASSERT_NE(plot, nullptr);
    const int at = plot->placeDecor(PartType::Table, { 1, 0, 1 }, 14, 0, 0);
    ASSERT_GE(at, 0);
    const int moved = plot->moveDecor(at, { 2, 0, 1 }, FreeXform{ 0, 0, 0 });
    ASSERT_GE(moved, 0);
    const Vector3 eye{ 0, 102, 0 }, look{ 0, 0, 1 };
    const DecorHold hold{ plot, moved, eye, look };
    EXPECT_EQ(BuildTool_DecorHeld(hold, set, eye, look), plot);
    EXPECT_EQ(BuildTool_DecorHeld(hold, set, eye, { 0.1f, 0, 0.995f }), nullptr);
    EXPECT_EQ(BuildTool_DecorHeld(hold, set, { 1, 102, 0 }, look), nullptr);
    ASSERT_TRUE(plot->remove(moved));
    EXPECT_EQ(BuildTool_DecorHeld(hold, set, eye, look), nullptr);
}
TEST(BuildAim, TestAimPinsTheAimUntilCleared) { // (#1796)
    BuildTool_TestAimClear();
    EXPECT_EQ((int)BuildTool_AimedType(), (int)PartType::Count);
    BuildTool_TestAim(7, 3, 2, PartType::Furnace);
    EXPECT_EQ((int)BuildTool_AimedType(), (int)PartType::Furnace);
    const PlayerInput in; MachineInteract(UnitTest::FieldOnlyScene(), in); // (#1796) the pin survives MachineInteract
    EXPECT_EQ((int)BuildTool_AimedType(), (int)PartType::Furnace); // fails with Count if the guard is not the first line
    BuildTool_TestAimClear();
    EXPECT_EQ((int)BuildTool_AimedType(), (int)PartType::Count);
}
// #1578 (playtest: a ladder placed against a wall showed its edge): automatic facing turns a ladder's climbing face out of the
// wall (its frame against the wall), and a machine's front (local +z) as before.
TEST(BuildFacing, LadderClimbingFaceOutOfTheWallMachinesFrontAsBefore) {
    for (const Int3 out : { Int3{ 1, 0, 0 }, Int3{ -1, 0, 0 }, Int3{ 0, 0, 1 }, Int3{ 0, 0, -1 } }) {
        Part ladder{ PartType::Ladder, { 0, 0, 0 }, (uint8_t)BuildTool_AutoOrient((int)PartType::Ladder, out), 0 };
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(ladder, fp);
        ASSERT_EQ(fp.size(), 1u);
        const Vector3 n = fp[0].second.n[0]; // the frame's open side: the cell beyond its climbing face
        EXPECT_EQ(Int3({ (int)lroundf(n.x), (int)lroundf(n.y), (int)lroundf(n.z) }), out) << "ladder, out of the wall (" << out.x << ", " << out.z << ")";
        const int* m = Orientation(BuildTool_AutoOrient((int)PartType::Chest, out));
        EXPECT_EQ(Int3({ m[2], m[5], m[8] }), out) << "a chest's front, out of the wall (" << out.x << ", " << out.z << ")";
    }
}
// #1684: a vault unlock and a lever pull are one shared edit; the part changes it records, replayed on another plot in order
// (as a client applies the host's MsgPlotEdit), leave that plot with the same parts (indices included).
static void ReplayPartEdits(Plot& plot, const std::vector<PartEdit>& edits) {
    for (const PartEdit& e : edits) {
        if (e.remove) plot.remove(e.index);
        else EXPECT_EQ(plot.place(e.part), e.index);
    }
}
static void ExpectSameParts(const Plot& a, const Plot& b) {
    ASSERT_EQ(a.parts.size(), b.parts.size());
    for (size_t i = 0; i < a.parts.size(); ++i) {
        EXPECT_EQ((int)a.parts[i].type, (int)b.parts[i].type) << "part " << i;
        EXPECT_EQ(a.parts[i].material, b.parts[i].material) << "part " << i;
        EXPECT_EQ(a.parts[i].origin, b.parts[i].origin) << "part " << i;
    }
}
TEST(DungeonEdits, VaultUnlockOpensBothHalvesAndReplaysOnAClient) {
    Plot host, client;
    for (Plot* p : { &host, &client }) {
        p->place(Part{ PartType::Gate, { 4, 0, 4 }, 0, 1 });
        p->place(Part{ PartType::Gate, { 4, 2, 4 }, 0, 1 });
        p->place(Part{ PartType::Gate, { 20, 0, 4 }, 0, 1 }); // another vault door: stays locked
    }
    EXPECT_EQ(Dungeon_UnlockVault(host, 2 + 99), 0);          // no such part
    std::vector<PartEdit> edits;
    EXPECT_EQ(Dungeon_UnlockVault(host, 1, &edits), 2);        // the aimed half opens its other half too
    EXPECT_EQ(host.parts[3].material, 0);
    EXPECT_EQ(host.parts[4].material, 0);
    EXPECT_TRUE(GateLocked(host.parts[2]));
    EXPECT_EQ(Dungeon_UnlockVault(host, 3), 0);                // already open: not a vault door any more
    ReplayPartEdits(client, edits);
    ExpectSameParts(host, client);
}
TEST(DungeonEdits, LeverOpensPortcullisesWithin12mOnly) {
    Plot host, client;
    for (Plot* p : { &host, &client }) {
        p->place(Part{ PartType::Lever, { 0, 0, 0 }, 0, 0 });
        p->place(Part{ PartType::Gate, { 10, 0, 0 }, 0, 2 });  // 5 m: opens
        p->place(Part{ PartType::Gate, { 40, 0, 0 }, 0, 2 });  // 20 m: stays shut
        p->place(Part{ PartType::Gate, { 0, 0, 10 }, 0, 1 });  // a vault door: not a portcullis
    }
    EXPECT_EQ(Dungeon_PullLever(host, 3), -1);                 // not a lever
    std::vector<PartEdit> edits;
    EXPECT_EQ(Dungeon_PullLever(host, 0, &edits), 1);
    EXPECT_EQ(host.parts[4].material, 1);                      // the lever, down
    EXPECT_EQ(host.parts[5].material, 0);                      // the near portcullis, open
    EXPECT_TRUE(GatePortcullis(host.parts[2]));                // the far one, shut
    EXPECT_TRUE(GateLocked(host.parts[3]));
    EXPECT_EQ(Dungeon_PullLever(host, 4), -1);                 // already down
    ReplayPartEdits(client, edits);
    ExpectSameParts(host, client);
}

TEST(DungeonEdits, ToggleHatchInRunCellKeepsThePart) {
    Plot host;
    ASSERT_EQ(host.place(Part{ PartType::Hatch, { 0, 0, 0 }, 0, 0 }), 0);
    ConduitRun run; run.material = "basic";
    run.points = { { 0, 0, 4 }, { 16, 0, 4 } }; // the hatch's cell {0,0,0}
    ASSERT_EQ(host.addBelt(run), 1);
    std::vector<PartEdit> edits;
    EXPECT_EQ(Station_ToggleHatch(host, 0, &edits), 1);
    ASSERT_FALSE(edits.empty());
    const int at = edits.back().index;
    ASSERT_GE(at, 0) << "the hatch is placed again, not deleted";
    EXPECT_TRUE(HatchOpen(host.parts[at]));
    EXPECT_EQ(host.parts[at].origin, (Int3{ 0, 0, 0 }));
}

TEST(DungeonEdits, HatchTogglesOpenAndShutAndTheClientFollows) { // (#1275)
    Plot host, client;
    for (Plot* p : { &host, &client }) {
        p->place(Part{ PartType::Cube, { 3, 0, 0 }, 0, 0 });
        p->place(Part{ PartType::Hatch, { 0, 0, 0 }, 0, 0 });
    }
    EXPECT_EQ(Station_ToggleHatch(host, 0), -1);               // a cube: not a hatch
    std::vector<PartEdit> edits;
    EXPECT_EQ(Station_ToggleHatch(host, 1, &edits), 1);        // shut -> open (the part is placed again, at the index the edit names)
    const int at = edits.back().index;
    EXPECT_TRUE(HatchOpen(host.parts[at]));
    EXPECT_EQ(Station_ToggleHatch(host, at, &edits), 0);       // open -> shut
    EXPECT_TRUE(HatchShut(host.parts[edits.back().index]));
    ReplayPartEdits(client, edits);
    ExpectSameParts(host, client);
}

TEST(DungeonEdits, ToggledDamagedHatchKeepsItsDamage) { // (#1275)
    Plot p;
    p.place(Part{ PartType::Hatch, { 0, 0, 0 }, 0, 0 });
    p.damage[0] = 1.0f;
    for (int want : { 1, 0 }) {
        ASSERT_EQ(Station_ToggleHatch(p, p.partAt({ 0, 0, 0 })), want);
        const int at = p.partAt({ 0, 0, 0 });
        ASSERT_EQ(p.damage.count(at), 1u);
        EXPECT_FLOAT_EQ(p.damage.at(at), 1.0f);
    }
}

TEST(DungeonEdits, AirlockDoorsAreInterlocked) { // (#1275)
    Plot p;
    p.place(Part{ PartType::Airlock, { 0, 0, 0 }, 0, 0 });   // 0: the inner door
    p.place(Part{ PartType::Airlock, { 2, 0, 0 }, 0, 0 });   // 1: the outer door, 1 m away
    p.place(Part{ PartType::Airlock, { 40, 0, 0 }, 0, 0 });  // 2: a lock 20 m away
    std::vector<PartEdit> edits;
    auto toggle = [&](int x) { return Station_ToggleHatch(p, p.partAt({ x, 0, 0 }), &edits); }; // (a toggle places the part again: find it by its cell)
    ASSERT_EQ(toggle(0), 1);                                 // the inner door opens
    EXPECT_EQ(toggle(2), -2);                                // the outer one refuses while it is open
    EXPECT_EQ(toggle(40), 1);                                // a far lock is not affected
    ASSERT_EQ(toggle(0), 0);                                 // the inner door shuts
    EXPECT_EQ(toggle(2), 1);                                 // now the outer one opens
}

TEST(SpellHost, FocusFilterStripsSecondaryOnlyWithAFocus) {
    const uint64_t rmb = 1ull << (int)Act::Secondary, lmb = 1ull << (int)Act::Primary;
    PlayerInput in; in.held = rmb | lmb; in.pressed = rmb; in.released = rmb | lmb;
    const PlayerInput kept = Focus_StripRmb(in, false);
    EXPECT_EQ(kept.held, rmb | lmb); EXPECT_EQ(kept.pressed, rmb); EXPECT_EQ(kept.released, rmb | lmb);
    const PlayerInput cut = Focus_StripRmb(in, true);
    EXPECT_EQ(cut.held, lmb); EXPECT_EQ(cut.pressed, 0u); EXPECT_EQ(cut.released, lmb);
    for (int m = 0; m < 16; ++m) {
        const bool magic = (m & 1) != 0, build = (m & 2) != 0, takes = (m & 4) != 0, focus = (m & 8) != 0;
        EXPECT_EQ(Focus_CastsRmbRule(magic, build, takes, focus), magic && !build && !takes && focus) << m;
    }
}

TEST(BuildHintLayout, At960x540AboveHotbarAndAt1920Unchanged) {
    const Rectangle hotbar960{ 276.5f, 483.2f, 407.0f, 38.0f };
    const Rectangle vitals960{ 10.0f, 444.0f, 156.0f, 66.0f };
    const std::vector<int> ys960 = BuildHintYs(486, 2, 24, 20, 480.0f, hotbar960, vitals960, 540);
    ASSERT_EQ(ys960, (std::vector<int>{ 398, 422 }));
    for (int y : ys960) { // no line rect intersects either rect
        const Rectangle line{ 10.0f, (float)y, 480.0f, 20.0f };
        for (const Rectangle& o : { hotbar960, vitals960 }) {
            EXPECT_FALSE(line.x < o.x + o.width && o.x < line.x + line.width && line.y < o.y + o.height && o.y < line.y + line.height);
        }
    }
    EXPECT_EQ(BuildHintYs(510, 1, 24, 20, 726.0f, hotbar960, vitals960, 540), (std::vector<int>{ 422 }));
    const Rectangle hotbar1920{ 756.5f, 972.8f, 694.0f, 64.0f };
    const Rectangle vitals1920{ 20.0f, 888.77f, 260.0f, 110.0f };
    EXPECT_EQ(BuildHintYs(1026, 2, 24, 20, 726.0f, hotbar1920, vitals1920, 1080), (std::vector<int>{ 1026, 1050 }));
    EXPECT_EQ(BuildHintYs(1050, 1, 24, 20, 726.0f, hotbar1920, vitals1920, 1080), (std::vector<int>{ 1050 }));
    EXPECT_EQ(BuildHintYs(486, 2, 24, 20, 480.0f, Rectangle{}, Rectangle{}, 540), (std::vector<int>{ 486, 510 }));
}

TEST(BuildHintLayout, TwoLineAt960LabelAboveFirstHint) {
    // 960x540 two-line hint at 398/422 vs label pref 390 (22 px): label moves to 374, ending 2 px above the hint.
    EXPECT_EQ(BuildLabelY(390, 22, 398, 20), 374);
    EXPECT_LE(374 + 22, 398);
    // One-line hint at 422 and the 1920 two-line hint at 1026 do not overlap the label: prefY kept.
    EXPECT_EQ(BuildLabelY(390, 22, 422, 20), 390);
    EXPECT_EQ(BuildLabelY(930, 22, 1026, 20), 930);
}

TEST(BuildTool, ResearchTablePlacementCountsArcaneTableOnce) {
    QuestBookState book;
    QuestBook_Select(&book);
    BuildTool_CountArcaneTable(Part{ PartType::ResearchTable, { 0, 0, 0 }, 0, 0 });
    BuildTool_CountArcaneTable(Part{ PartType::Chest, { 0, 0, 0 }, 0, 0 });
    QuestBook_Select(nullptr);
    EXPECT_DOUBLE_EQ(book.counts["arcane_table"], 1.0) << "a chest is not a research table";
}

// (#7026) restores the globals the full-inventory tests fill, even on an early ASSERT return.
struct FullInventoryGuard6951 {
    Inventory savedInventory; DVec3 savedPosition; Planetoid* savedNearest;
    FullInventoryGuard6951() : savedInventory(inventory), savedPosition(player.position), savedNearest(player.nearest) { Combat_Reset(); }
    ~FullInventoryGuard6951() { inventory = savedInventory; player.position = savedPosition; player.nearest = savedNearest; Combat_Reset(); }
};

TEST(BuildTool, RemovedPartOnFullInventoryDropsAtFeet6951) {
    FullInventoryGuard6951 guard;
    Planetoid body("unit-ownpart-6951", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, 60000.0f);
    player.nearest = &body;
    player.position = DVec3{ 0.0, 60000.0, 0.0 };
    ++inventory.muted; inventory.addAmount("dirt", 1e9); --inventory.muted; // every cell full
    GiveRemovedPart(Part{ PartType::Chest, { 0, 0, 0 }, 0, 0 });
    EXPECT_EQ(inventory.count(PartItem(Part{ PartType::Chest, { 0, 0, 0 }, 0, 0 })), 0);
    EXPECT_FALSE(inventory.overflowed) << "dropped, not lost: no lost toast";
    std::vector<InvSlot> pile;
    ASSERT_TRUE(Combat_TakePileNear("unit-ownpart-6951", body.toLocalD(player.position).toFloat(), 10.0f, pile));
    ASSERT_EQ(pile.size(), 1u);
    EXPECT_EQ(pile[0].id, PartItem(Part{ PartType::Chest, { 0, 0, 0 }, 0, 0 }));
    EXPECT_EQ(pile[0].centi, (int64_t)PartCostCount(PartType::Chest) * 100);
}

TEST(BuildTool, KeystoneRefundOnFullInventoryDropsAtFeet6951) { // (#3859) the keystone refund now uses GiveRemovedPart too
    FullInventoryGuard6951 guard;
    Planetoid body("unit-keystone-6951", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, 60000.0f);
    player.nearest = &body;
    player.position = DVec3{ 0.0, 60000.0, 0.0 };
    ++inventory.muted; inventory.addAmount("dirt", 1e9); --inventory.muted;
    GiveRemovedPart(Part{ PartType::Arch, { 0, 0, 0 }, 0, 0 });
    EXPECT_FALSE(inventory.overflowed) << "dropped, not lost: no lost toast";
    std::vector<InvSlot> pile;
    ASSERT_TRUE(Combat_TakePileNear("unit-keystone-6951", body.toLocalD(player.position).toFloat(), 10.0f, pile));
    ASSERT_EQ(pile.size(), 1u);
    EXPECT_EQ(pile[0].id, PartItem(Part{ PartType::Arch, { 0, 0, 0 }, 0, 0 }));
    EXPECT_EQ(pile[0].centi, (int64_t)PartCostCount(PartType::Arch) * 100);
}
#endif
