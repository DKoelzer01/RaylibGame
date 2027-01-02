#include "belttool.h"
#include "audio.h"
#include "buildtool.h"
#include "factory.h"
#include "gameui.h"
#include "hostserver.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "plots.h"
#include "researchgate.h"
#include "terraintool.h"
#include "uipalette.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <cmath>
#include <map>

BeltToolNetEdit gBeltToolNetEdit;
TubeFilterNetEdit gTubeFilterNetEdit;

namespace {
constexpr int kMaxRunSlots = 32 * 8;   // GUESS: a drag reaches at most 32 cells (16 m) along each axis
constexpr float kDragReach = 24.0f;    // m: how far the drag's floor plane is followed along the view

int Get(CInt3 p, int axis) { return axis == 0 ? p.x : axis == 1 ? p.y : p.z; }
void Set(CInt3& p, int axis, int v) { (axis == 0 ? p.x : axis == 1 ? p.y : p.z) = v; }
int EvenSlot(float plotMetres) { return 2 * (int)lroundf(plotMetres / kCellSize * 4.0f); } // the nearest even slot
int FloorDiv8(int s) { return s >= 0 ? s / 8 : -((-s + 7) / 8); }

bool MachineType(PartType t) { return IsMachine(t) || t == PartType::MbController || t == PartType::MbHatch; } // as the factory's layout (factory.cpp)
int MachineAt(const Plot& plot, Int3 cell) {
    const int i = plot.partAt(cell);
    return i >= 0 && i < (int)plot.parts.size() && MachineType(plot.parts[i].type) ? i : -1;
}

// The tool's state (the local player's: a remote player's placing arrives as a finished run in a later PR).
bool beltMode = true;               // false: the conveyor item places the old cell conveyor
bool TubeMode() { return buildTool.variant == kTubeVariant; } // (#1695) the hotbar's tube item arms tube runs
struct Drag {
    bool on = false, bench = false;
    uint64_t body = 0;
    uint32_t plot = 0;
    CInt3 a, b;
    bool xFirst = true, reversed = false;
    int tube = 0; // (#1695) the tube under the crosshair when RMB went down: a release without a drag opens its filter
    int lift = 0; // (#3997) cells the far end is raised (+) / lowered (-) below the start's layer: the bare wheel during the drag
} drag;
struct Hover {
    Planetoid* body = nullptr;
    Plot* plot = nullptr;
    CInt3 slot;
    bool on = false;
    int belt = 0;                   // the belt under the crosshair (LMB takes it up)
} hover;
ConduitRun planned;
ConduitPlaceResult plannedCheck;
std::string plannedWrongSide;
Plot* planPlot = nullptr;
Planetoid* planBody = nullptr;
Planetoid* benchShow = nullptr;     // BeltTool_BenchShow

Plot* PlotById(Planetoid* body, uint32_t id) { return body && body->plots ? body->plots->byId(id) : nullptr; }
} // namespace

// ---------------------------------------------------------------------------------------------
// Pure parts
// ---------------------------------------------------------------------------------------------

std::vector<CInt3> BeltTool_Route(CInt3 a, CInt3 b, bool xFirst, int* firstAxis, int* lastAxis, bool lift) {
    if (a == b) return {};
    if (lift && b.y != a.y) { // (#3997) a lift: b keeps its layer, one axis per segment
        if (a.x == b.x && a.z == b.z) {
            if (firstAxis) *firstAxis = 1;
            if (lastAxis) *lastAxis = 1;
            return { a, b };
        }
        const int haxis = a.x == b.x ? 2 : a.z == b.z ? 0 : (xFirst ? 0 : 2);
        if (firstAxis) *firstAxis = haxis;
        if (lastAxis) *lastAxis = 1;
        if (a.x != b.x && a.z != b.z) // both horizontal axes differ: two horizontal segments on the start's layer, then the climb at b's x and z
            return { a, xFirst ? CInt3{ b.x, a.y, a.z } : CInt3{ a.x, a.y, b.z }, CInt3{ b.x, a.y, b.z }, b };
        const CInt3 corner = a.x == b.x ? CInt3{ a.x, a.y, b.z } : CInt3{ b.x, a.y, a.z };
        return { a, corner, b };
    }
    b.y = a.y; // one floor layer
    if (a.x == b.x || a.z == b.z) {
        const int axis = a.x == b.x ? 2 : 0;
        if (firstAxis) *firstAxis = axis;
        if (lastAxis) *lastAxis = axis;
        return { a, b };
    }
    if (firstAxis) *firstAxis = xFirst ? 0 : 2;
    if (lastAxis) *lastAxis = xFirst ? 2 : 0;
    const CInt3 corner = xFirst ? CInt3{ b.x, a.y, a.z } : CInt3{ a.x, a.y, b.z };
    return { a, corner, b };
}

CInt3 BeltTool_SnapEnd(const Plot& plot, CInt3 p, int axis, int sign, bool start) {
    Int3 cell{ FloorDiv8(p.x), FloorDiv8(p.y), FloorDiv8(p.z) };
    const int m = MachineAt(plot, cell);
    if (m < 0) return p;
    // The machine's outermost cell along the travel: an end walks back against it (the face it was entered by), a start
    // forward with it (the face it leaves by).
    const int step = start ? sign : -sign;
    for (;;) {
        Int3 n = cell;
        (axis == 0 ? n.x : n.z) += step;
        if (plot.partAt(n) != m) break;
        cell = n;
    }
    const int across = axis == 0 ? 2 : 0;
    CInt3 q{ cell.x * 8, cell.y * 8, cell.z * 8 };
    // A start leaves by the face toward +sign; an end enters by the face toward -sign. Slot 0 is the -axis face's layer,
    // 6 the even slot by the +axis face's layer 7 (Conduit_BeltEndAtPort allows one slot off along the axis).
    const bool plusFace = start ? sign > 0 : sign < 0;
    Set(q, axis, Get(q, axis) + (plusFace ? 6 : 0));
    Set(q, across, Get(q, across) + 4); // the face centre across (u = 4: slot 3 or 4, one off is allowed)
    return q;
}

std::vector<CInt3> BeltTool_Plan(const Plot& plot, CInt3 a, CInt3 b, bool xFirst, bool lift) {
    int fa = 0, la = 0;
    std::vector<CInt3> pts = BeltTool_Route(a, b, xFirst, &fa, &la, lift);
    if (pts.size() < 2) return pts;
    if (lift && a.y != b.y) { // (#3997) a lift route: only the start snaps (SnapEnd is x/z only); the lifted
        // end stays where the drag left it (BeltEnd::None)
        if (fa == 1) return pts;
        const int s0 = Get(pts[1], fa) > Get(pts[0], fa) ? 1 : -1;
        const CInt3 a2 = BeltTool_SnapEnd(plot, pts[0], fa, s0, true);
        if (a2 == pts[0]) return pts;
        return BeltTool_Route(a2, b, xFirst, nullptr, nullptr, true);
    }
    const size_t n = pts.size();
    const int s0 = Get(pts[1], fa) > Get(pts[0], fa) ? 1 : -1;
    const int s1 = Get(pts[n - 1], la) > Get(pts[n - 2], la) ? 1 : -1;
    CInt3 a2 = BeltTool_SnapEnd(plot, pts[0], fa, s0, true);
    CInt3 b2 = BeltTool_SnapEnd(plot, pts[n - 1], la, s1, false);
    const bool aSnapped = !(a2 == pts[0]), bSnapped = !(b2 == pts[n - 1]);
    if (!aSnapped && !bSnapped) return pts;
    if (b2.y != a2.y) { // a machine on another floor layer: the start's layer for the free end, else the snapped ends as they are
        if (!aSnapped) a2.y = b2.y;
        else if (!bSnapped) b2.y = a2.y;
    }
    if (fa == la) { // a straight run: the free end follows the port end across (two snapped ends in one row share it)
        const int across = fa == 0 ? 2 : 0;
        if (aSnapped && !bSnapped) Set(b2, across, Get(a2, across));
        if (bSnapped && !aSnapped) Set(a2, across, Get(b2, across));
        if (a2 == b2) return {};
        return { a2, b2 };
    }
    std::vector<CInt3> out = BeltTool_Route(a2, b2, fa == 0);
    if (out.size() >= 2) out.back().y = b2.y; // (Route puts b on a's layer; a layer mismatch stays and the check says so)
    return out;
}

std::vector<ConduitPortAt> BeltTool_Ports(const Plot& plot) {
    std::vector<ConduitPortAt> ports;
    std::vector<std::pair<Int3, CellShape>> fp;
    for (size_t i = 0; i < plot.parts.size(); ++i) {
        const Part& part = plot.parts[i];
        if (part.type == PartType::Count || !MachineType(part.type)) continue;
        Plot::Footprint(part, fp);
        std::vector<CInt3> cells;
        for (const auto& [c, shape] : fp) cells.push_back({ c.x, c.y, c.z });
        const std::vector<ConduitPortAt> mine = Conduit_CellPorts(cells, Factory::DeclaredPorts(part.type, part.material), PartFacing(part.orient), Factory::PortsDirected(part.type, part.material));
        ports.insert(ports.end(), mine.begin(), mine.end());
    }
    return ports;
}

// (#3064) A planned run docked on the wrong side of a directed hatch: end 0 loads (sink=false), end 1 sinks
// (sink=true). The first wrong-side port in BeltTool_Ports order names the reason; "" when neither end is wrong.
std::string BeltTool_WrongSideWhy(const Plot& plot, const ConduitRun& run) {
    if (run.points.size() < 2) return "";
    const std::vector<ConduitPortAt> ports = BeltTool_Ports(plot);
    for (int end : { 0, 1 }) {
        const CInt3 p = end == 0 ? run.points.front() : run.points.back();
        const CInt3 next = end == 0 ? run.points[1] : run.points[run.points.size() - 2];
        for (const ConduitPortAt& port : ports)
            if (Conduit_EndWrongSide(run, p, next, port, end == 1))
                return port.kind == ConduitPortKind::ItemIn ? "wrong side: this hatch only takes in"
                                                           : "wrong side: this hatch only gives out";
    }
    return "";
}

std::vector<ConduitJoint> BeltTool_Joints(const Plot& plot) {
    return Conduit_Joints(plot.belts, BeltTool_Ports(plot));
}

ConduitPlaceResult BeltTool_Check(const Plot& plot, const ConduitRun& run, const std::function<bool(CInt3 cell)>& ground) {
    ConduitOccupancy occ;
    std::map<int, ConduitRun> runs;
    for (const ConduitRun& r : plot.belts) { occ.add(r); runs[r.id] = r; }
    int lowY = INT32_MAX; // (#3997) the run's lowest cell layer
    for (const CInt3& p : run.points) lowY = std::min(lowY, FloorDiv8(p.y));

    std::map<CInt3, bool> solid; // per cell: Conduit_CheckPlace asks per slot
    auto solidCell = [&](CInt3 c) {
        const auto it = solid.find(c);
        if (it != solid.end()) return it->second;
        const int pi = plot.partAt({ c.x, c.y, c.z });
        // (#3997 through-wall) part cells block only above the run's lowest layer, and only machines do;
        // parts below it are support. Machines stay solid: run ends dock on their ports.
        const bool s = pi >= 0 ? (c.y < lowY || MachineType(plot.parts[pi].type)) : (ground && ground(c));
        solid[c] = s;
        return s;
    };
    ConduitPlaceResult res = Conduit_CheckPlace(run, occ, runs, solidCell, BeltTool_Ports(plot));
    if (res.ok) {
        for (int axis : { 0, 2 }) {
            int lo = INT32_MAX, hi = INT32_MIN;
            for (const CInt3& p : run.points) { lo = std::min(lo, Get(p, axis)); hi = std::max(hi, Get(p, axis)); }
            if (hi - lo > kMaxRunSlots) { res.ok = false; res.why = "too long (32 cells at most)"; }
        }
    } else if (res.why.empty() && !res.blocked.empty()) {
        res.why = "blocked: it needs open floor with something solid under it";
    }
    return res;
}

std::function<bool(CInt3 cell)> BeltTool_Ground(const Planetoid& body, const Plot& plot) {
    return [&body, &plot](CInt3 c) {
        if (!body.field) return false;
        const Vector3 local = plot.toBody({ (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + 0.5f) * kCellSize });
        return body.field->density(local, body.edits.get()) >= ISO_LEVEL; // (float is fine: a solid test, 4 mm steps)
    };
}

int BeltTool_RunAt(const Plot& plot, CInt3 slot) {
    for (const ConduitRun& r : plot.belts)
        for (const CInt3& s : Conduit_Slots(r))
            if (s == slot || (s.x == slot.x && s.z == slot.z && s.y == slot.y + 1)) return r.id;
    return 0;
}

int BeltTool_Cost(const ConduitRun& run) {
    const ConduitMaterial* mat = Conduit_Materials().find(run.material.empty() ? kBeltMaterial : run.material);
    return mat ? Conduit_Cost(run, *mat) : 0;
}

const char* BeltTool_Item(const ConduitRun& run) {
    const ConduitMaterial* mat = Conduit_Materials().find(run.material.empty() ? kBeltMaterial : run.material);
    return mat ? mat->item.c_str() : "conveyor";
}

const char* BeltTool_ModeLabel(bool tubeMode) { return tubeMode ? "TUBE" : "BELT"; }

bool BeltTool_Place(Planetoid& body, Plot& plot, ConduitRun run, bool charge, std::string* why) {
    if (TubeMode()) { run.kind = ConduitKind::Tube; run.size = kTubeWidth; if (run.material.empty()) run.material = kTubeMaterial; }
    else { run.kind = ConduitKind::Belt; run.size = kBeltWidth; if (run.material.empty()) run.material = kBeltMaterial; }
    // Raise a floor-layer tube by 1 slot (idempotent: already-raised runs have y % 8 == 1).
    if (run.kind == ConduitKind::Tube && std::all_of(run.points.begin(), run.points.end(), [](CInt3 p) { return p.y % 8 == 0; }))
        for (CInt3& p : run.points) p.y += 1; // 1 slot
    const ConduitPlaceResult res = BeltTool_Check(plot, run, BeltTool_Ground(body, plot));
    if (!res.ok) { if (why) *why = res.why; return false; }
    if (charge && ResearchGate_On() && !terrainTool.creative && !ResearchGate_PartAllowed(ResearchGate_Team(), PartType::Conveyor)) {
        const ResearchNode* n = ResearchGate_NodeForPart(PartType::Conveyor);
        if (why) *why = std::string("research ") + (n ? n->name : "conveyors") + " first";
        return false;
    }
    const int cost = BeltTool_Cost(run);
    const char* item = BeltTool_Item(run);
    if (charge && !terrainTool.creative && !inventory.remove(item, cost)) {
        if (why) *why = TextFormat("needs %d %s (have %d)", cost, item, inventory.count(item));
        return false;
    }
    const int placed = run.kind == ConduitKind::Tube ? plot.addRun(std::move(run)) : plot.addBelt(std::move(run));
    if (placed == 0) { // (the check passed Conduit_ValidRun: not reached)
        if (charge && !terrainTool.creative) inventory.add(item, cost);
        if (why) *why = "not a valid belt";
        return false;
    }
    Host_BroadcastBelt(body, plot, plot.belts.back(), false); // (#5877) a host's own player: the clients hear it
    return true;
}

bool BeltTool_Remove(Planetoid& body, Plot& plot, int id, bool refund) {
    const auto it = std::find_if(plot.belts.begin(), plot.belts.end(), [id](const ConduitRun& b) { return b.id == id; });
    if (it == plot.belts.end()) return false;
    const int cost = BeltTool_Cost(*it);
    const std::string item = BeltTool_Item(*it);
    const ConduitRun gone = *it;
    if (!plot.removeBelt(id)) return false;
    Host_BroadcastBelt(body, plot, gone, true); // (#5877)
    // The items riding it come back through the factory's refunds (a removed run's items go to the plot's refundTo).
    if (refund && !terrainTool.creative) inventory.add(item, cost);
    return true;
}

bool BeltTool_IsClick(CInt3 a, CInt3 b, int lift) { return lift == 0 && a.y == b.y && std::abs(a.x - b.x) <= 2 && std::abs(a.z - b.z) <= 2; }

bool TubeFilter_Check(const Plot& plot, int runId, const std::vector<std::string>& filter, const std::function<bool(Vector3)>& inReach,
                      const std::function<bool(Vector3)>& claimed, NetPartRefusal* why) {
    auto refuse = [&](NetPartRefusal r) { if (why) *why = r; return false; };
    const auto it = std::find_if(plot.belts.begin(), plot.belts.end(), [runId](const ConduitRun& r) { return r.id == runId; });
    if (it == plot.belts.end() || it->kind != ConduitKind::Tube) return refuse(NetPartRefusal::NoPart);
    if (filter.size() > (size_t)kTubeFilterMax) return refuse(NetPartRefusal::Kind);
    for (size_t i = 0; i < filter.size(); ++i)
        if (!itemDB.find(filter[i]) || IsWildcardItem(filter[i]) || std::find(filter.begin(), filter.begin() + (ptrdiff_t)i, filter[i]) != filter.begin() + (ptrdiff_t)i)
            return refuse(NetPartRefusal::Kind);
    // The run's centreline, a point a cell: a long tube is set from anywhere along it, but no point of it may be in another
    // team's claim (the filter acts on the whole run).
    bool reached = false;
    for (size_t s = 0; s + 1 < it->points.size(); ++s) {
        const CInt3 a = it->points[s], b = it->points[s + 1];
        const int len = std::max({ std::abs(b.x - a.x), std::abs(b.y - a.y), std::abs(b.z - a.z) });
        for (int t = 0;; t = std::min(t + 8, len)) {
            const float k = len ? (float)t / (float)len : 0.0f;
            const Vector3 at = plot.toBody({ (a.x + (b.x - a.x) * k) * kCellSize / 8.0f, (a.y + (b.y - a.y) * k) * kCellSize / 8.0f, (a.z + (b.z - a.z) * k) * kCellSize / 8.0f });
            if (claimed && claimed(at)) return refuse(NetPartRefusal::Claim);
            reached = reached || inReach(at);
            if (t >= len) break;
        }
    }
    return reached ? true : refuse(NetPartRefusal::Reach);
}

// This player's reach, as the host's (its slack).
static std::function<bool(Vector3)> PlayerReach(Scene& world, const Planetoid& body) {
    const Vector3 me = body.toLocalOf(player.position, world.renderOrigin);
    const float reach = buildTool.reach + 2.5f;
    return [me, reach, scale = body.scale](Vector3 at) { return Vector3Distance(at, me) * scale <= reach; };
}

bool TubeFilter_InReach(Scene& world, const Planetoid& body, const Plot& plot, const ConduitRun& run) {
    return TubeFilter_Check(plot, run.id, {}, PlayerReach(world, body), nullptr, nullptr);
}

bool TubeFilter_Request(Scene& world, Planetoid& body, Plot& plot, int runId, const std::vector<std::string>& filter) {
    if (gTubeFilterNetEdit) { gTubeFilterNetEdit(body, plot, runId, filter); return true; }
    NetPartRefusal why = NetPartRefusal::NoPart;
    if (!TubeFilter_Check(plot, runId, filter, PlayerReach(world, body), nullptr, &why)) {
        GameUI_Toast(TextFormat("Can't set the filter: %s", NetPartRefusalText(why)));
        return false;
    }
    plot.setRunFilter(runId, filter);
    Host_BroadcastTubeFilter(body, plot, runId, filter); // (a host's own player: the clients hear it)
    return true;
}

namespace { void Replan(); }
void BeltTool_BenchDrag(Planetoid* body, Plot* plot, CInt3 a, CInt3 b, bool xFirst) {
    if (!plot || !body) { drag = Drag{}; planned = ConduitRun{}; plannedCheck = ConduitPlaceResult{}; plannedWrongSide.clear(); return; }
    drag.on = true; drag.bench = true;
    drag.body = body->id; drag.plot = plot->id; drag.a = a; drag.b = b; drag.xFirst = xFirst; drag.reversed = false;
    planPlot = plot; planBody = body;
    Replan();
}
void BeltTool_BenchShow(Planetoid* body) { benchShow = body; }
const ConduitRun& BeltTool_Planned() { return planned; }
const ConduitPlaceResult& BeltTool_PlannedCheck() { return plannedCheck; }

// ---------------------------------------------------------------------------------------------
// The tool
// ---------------------------------------------------------------------------------------------

bool BeltTool_On() { return buildTool.active && (beltMode || TubeMode()) && buildTool.part == (int)PartType::Conveyor; } // (#1695) tube mode arms the tool even when the wheel turned belt mode off: the tube item is a tool of its own, not a belt

bool BeltTool_Dragging() { return drag.on; } // (#3997)

void BeltTool_ForgetWorld() {
    drag = Drag{}; hover = Hover{}; planned = ConduitRun{}; plannedCheck = ConduitPlaceResult{}; plannedWrongSide.clear();
    planPlot = nullptr; planBody = nullptr; benchShow = nullptr;
}

void BeltTool_Cancel() {
    if (drag.bench) return;
    drag = Drag{}; planned = ConduitRun{}; plannedCheck = ConduitPlaceResult{}; plannedWrongSide.clear();
}

namespace {
// The floor point the crosshair is on: a part's top (the cell above), a machine's side (inside that cell, at its floor), any
// other part's side (the cell in front), or the ground by a plot (the cell whose floor is nearest the ground).
bool AimFloor(Scene& world, Planetoid& body, const DVec3& lo, Vector3 ld, Vector3 dir, Plot*& plotOut, CInt3& slot) {
    float best = buildTool.reach;
    Plot* hitPlot = nullptr;
    Int3 hitCell{}, hitFace{};
    if (body.plots)
        for (auto& pl : body.plots->plots) {
            Int3 c, f; float d;
            if (pl->raycast(lo, ld, best, c, f, d)) { best = d; hitPlot = pl.get(); hitCell = c; hitFace = f; }
        }
    TerrainHit th;
    const bool terrain = RaycastTerrain(world, Ray{ world.camera.position, dir }, buildTool.reach, th) && th.planetoid == &body;
    if (hitPlot && (!terrain || best <= th.distance)) {
        const Vector3 h = hitPlot->toPlot(lo + DVec3(Vector3Scale(ld, best)));
        Int3 cell = hitCell;
        if (hitFace.y > 0) cell.y += 1;                                         // on its top
        else if (hitFace.y == 0 && MachineAt(*hitPlot, hitCell) < 0) { cell.x += hitFace.x; cell.z += hitFace.z; } // in front of a wall
        else if (hitFace.y < 0) return false;                                   // under a part
        slot = { EvenSlot(h.x), cell.y * 8, EvenSlot(h.z) };
        if (hitFace.x != 0) slot.x = cell.x * 8 + (hitFace.x > 0 ? (MachineAt(*hitPlot, hitCell) >= 0 ? 6 : 0) : (MachineAt(*hitPlot, hitCell) >= 0 ? 0 : 6));
        if (hitFace.z != 0) slot.z = cell.z * 8 + (hitFace.z > 0 ? (MachineAt(*hitPlot, hitCell) >= 0 ? 6 : 0) : (MachineAt(*hitPlot, hitCell) >= 0 ? 0 : 6));
        plotOut = hitPlot;
        return true;
    }
    if (!terrain || !body.plots) return false;
    Plot* near = body.plots->plotFor(th.local, 6.0f, false);
    if (!near) return false;
    const Vector3 h = near->toPlot(th.local);
    slot = { EvenSlot(h.x), 8 * (int)lroundf(h.y / kCellSize), EvenSlot(h.z) };
    plotOut = near;
    return true;
}

// (#3997 step 2b) The bare wheel during a drag raises or lowers the far end one cell per click (the decision on #3997:
// no new Act, no keybind; Ctrl/Alt+wheel stays the belt-mode toggle, which cancels the drag and never reaches here).
void WheelLift(float wheel) {
    drag.lift += wheel > 0.0f ? 1 : -1;
    drag.lift = std::clamp(drag.lift, -8, 8); // +-8 cells (64 slots)
}
// The far end's y slot for the current drag: the start's layer plus the wheel lift.
int LiftEndY() { return drag.a.y + drag.lift * 8; }

// Where the drag's far end is: on a machine the crosshair is on, else where the view meets the start's floor layer.
bool DragEnd(Scene& world, Planetoid& body, Plot& plot, const DVec3& lo, Vector3 ld, Vector3 dir, CInt3& out) {
    Plot* p = nullptr;
    CInt3 s;
    if (AimFloor(world, body, lo, ld, dir, p, s) && p == &plot && MachineAt(plot, { FloorDiv8(s.x), FloorDiv8(s.y), FloorDiv8(s.z) }) >= 0) { out = s; return true; }
    const Vector3 o = plot.toPlot(lo);
    const Vector3 d{ Vector3DotProduct(ld, plot.east), Vector3DotProduct(ld, plot.up), Vector3DotProduct(ld, plot.north) };
    const float y = LiftEndY() / 8.0f * kCellSize;
    if (fabsf(d.y) < 1e-4f) return false;
    const float t = (y - o.y) / d.y;
    if (t <= 0.0f || t > kDragReach) return false;
    out = { EvenSlot(o.x + d.x * t), LiftEndY(), EvenSlot(o.z + d.z * t) };
    for (int axis : { 0, 2 }) // clamp to the run's reach
        Set(out, axis, std::clamp(Get(out, axis), Get(drag.a, axis) - kMaxRunSlots, Get(drag.a, axis) + kMaxRunSlots));
    return true;
}

void Replan() {
    planned = ConduitRun{};
    plannedCheck = ConduitPlaceResult{};
    plannedWrongSide.clear();
    if (!drag.on || !planPlot) return;
    if (TubeMode()) { planned.kind = ConduitKind::Tube; planned.size = kTubeWidth; planned.material = kTubeMaterial; }
    else { planned.kind = ConduitKind::Belt; planned.size = kBeltWidth; planned.material = kBeltMaterial; }
    planned.points = drag.reversed ? BeltTool_Plan(*planPlot, drag.b, drag.a, drag.xFirst, drag.lift != 0)
                                   : BeltTool_Plan(*planPlot, drag.a, drag.b, drag.xFirst, drag.lift != 0);
    // A tube's occupied block is centred on its path, so a floor-layer path would dip into the ground cell below.
    if (TubeMode()) for (CInt3& p : planned.points) p.y += 1; // 1 slot
    if (planned.points.size() < 2) { plannedCheck.why = "drag to lay a belt"; return; }
    plannedCheck = planBody ? BeltTool_Check(*planPlot, planned, BeltTool_Ground(*planBody, *planPlot)) : BeltTool_Check(*planPlot, planned, nullptr);
    if (planned.points.size() >= 2) plannedWrongSide = BeltTool_WrongSideWhy(*planPlot, planned);
}
} // namespace

bool BeltTool_Update(Scene& world, const PlayerInput& in) {
    // Ctrl/Alt+wheel on the conveyor: belts or the old cell conveyor (they work side by side until conveyors convert, #2052).
    if (buildTool.active && buildTool.part == (int)PartType::Conveyor && in.enabled && in.wheel != 0.0f
        && (IsKeyDown(KEY_LEFT_CONTROL) || IsKeyDown(KEY_RIGHT_CONTROL) || in.down(Act::AltMod))) { // Ctrl or the bound Alt (#1722)
        beltMode = !beltMode;
        drag = Drag{};
        GameUI_Toast(beltMode ? "Belts: drag RMB to lay a run" : "Cell conveyors (the old kind): RMB places one");
    }
    hover = Hover{};
    if (drag.bench) return false; // a scripted drag (BeltTool_BenchDrag plans it)
    if (!BeltTool_On()) { drag = Drag{}; planned = ConduitRun{}; return false; }
    Planetoid* body = player.nearest;
    if (!body) { drag = Drag{}; return false; }
    Vector3 dir, ld; DVec3 lo;
    player.aimRay(world, *body, lo, ld, dir);
    Plot* p = nullptr;
    CInt3 s;
    if (AimFloor(world, *body, lo, ld, dir, p, s)) {
        hover.body = body; hover.plot = p; hover.slot = s; hover.on = true;
        hover.belt = BeltTool_RunAt(*p, s);
    }
    if (drag.on) {
        Plot* dp = drag.body == body->id ? PlotById(body, drag.plot) : nullptr;
        if (!dp) { drag = Drag{}; return false; }
        planPlot = dp; planBody = body;
        if (in.hit(Act::Primary)) { drag = Drag{}; planned = ConduitRun{}; GameUI_Toast("Belt cancelled"); return true; }
        if (in.hit(Act::Rotate)) drag.xFirst = !drag.xFirst;
        if (in.hit(Act::Flip)) drag.reversed = !drag.reversed;
        if (in.wheel != 0.0f) WheelLift(in.wheel); // (#3997 step 2b) bare wheel: the end one cell up or down
        CInt3 e;
        if (DragEnd(world, *body, *dp, lo, ld, dir, e)) drag.b = e;
        Replan();
        if (!in.down(Act::Secondary) && drag.tube && BeltTool_IsClick(drag.a, drag.b, drag.lift)) { // (#1695) a click on a tube
            const int tube = drag.tube;
            drag = Drag{};
            planned = ConduitRun{};
            GameUI_OpenTubeFilter(body->id, dp->id, tube);
            return true;
        }
        if (!in.down(Act::Secondary)) { // released: lay it
            const ConduitRun run = planned;
            const ConduitPlaceResult check = plannedCheck;
            drag = Drag{};
            planned = ConduitRun{};
            if (run.points.size() < 2) return true;
            if (gBeltToolNetEdit && check.ok) { // (#2054) joined: the server checks, charges and lays it for everyone
                gBeltToolNetEdit(*body, *dp, run, 0);
                Audio_Play(Sfx::Build, 0.5f, 1.2f);
                return true;
            }
            std::string why;
            if (check.ok && BeltTool_Place(*body, *dp, run, true, &why)) {
                Audio_Play(Sfx::Build, 0.5f, 1.2f);
                GameUI_Toast(TextFormat("%s laid: %.1f cells", run.kind == ConduitKind::Tube ? "Tube" : "Belt", Conduit_Length(run) / 8.0f));
            } else {
                GameUI_Toast(TextFormat("Can't lay the %s: %s", run.kind == ConduitKind::Tube ? "tube" : "belt", check.ok ? why.c_str() : check.why.c_str()));
                Audio_Play(Sfx::Error, 0.5f);
            }
        }
        return true;
    }
    if (!in.enabled) return hover.belt != 0;
    if (hover.on && in.hit(Act::Secondary)) {
        drag = Drag{};
        drag.on = true; drag.body = body->id; drag.plot = hover.plot->id; drag.a = hover.slot; drag.b = hover.slot;
        if (TubeMode())
            for (const ConduitRun& r : hover.plot->belts)
                if (r.id == hover.belt && r.kind == ConduitKind::Tube) drag.tube = r.id;
        planPlot = hover.plot; planBody = body;
        return true;
    }
    if (hover.belt && in.hit(Act::Primary)) {
        if (gBeltToolNetEdit) { gBeltToolNetEdit(*body, *hover.plot, ConduitRun{}, hover.belt); Audio_Play(Sfx::Dismantle, 0.5f, 1.3f); hover.belt = 0; return true; } // (#2054)
        if (BeltTool_Remove(*body, *hover.plot, hover.belt, true)) Audio_Play(Sfx::Dismantle, 0.5f, 1.3f);
        hover.belt = 0;
        return true;
    }
    return hover.belt != 0;
}

// ---------------------------------------------------------------------------------------------
// Drawing: the run being dragged (green, or red with crosses) and the laid belt under the crosshair (orange: LMB takes it
// up), with flow arrows on each. Laid belts draw themselves (beltmodels, #2053).
// ---------------------------------------------------------------------------------------------

namespace {
constexpr float kSlotM = kCellSize / 8.0f; // m

void Box(Vector3 lo, Vector3 hi, Color fill, Color edge, bool cross) {
    const Vector3 v[8] = { { lo.x, lo.y, lo.z }, { hi.x, lo.y, lo.z }, { lo.x, hi.y, lo.z }, { hi.x, hi.y, lo.z },
                           { lo.x, lo.y, hi.z }, { hi.x, lo.y, hi.z }, { lo.x, hi.y, hi.z }, { hi.x, hi.y, hi.z } };
    if (fill.a > 0) {
        const int q[6][4] = { { 0, 1, 3, 2 }, { 4, 6, 7, 5 }, { 0, 2, 6, 4 }, { 1, 5, 7, 3 }, { 2, 3, 7, 6 }, { 0, 4, 5, 1 } };
        for (const auto& f : q) { DrawTriangle3D(v[f[0]], v[f[1]], v[f[2]], fill); DrawTriangle3D(v[f[0]], v[f[2]], v[f[3]], fill); }
    }
    const int e[12][2] = { { 0, 1 }, { 2, 3 }, { 4, 5 }, { 6, 7 }, { 0, 2 }, { 1, 3 }, { 4, 6 }, { 5, 7 }, { 0, 4 }, { 1, 5 }, { 2, 6 }, { 3, 7 } };
    for (const auto& ed : e) DrawLine3D(v[ed[0]], v[ed[1]], edge);
    if (cross) { DrawLine3D(v[2], v[7], edge); DrawLine3D(v[3], v[6], edge); } // the top's diagonals: a cue beyond the colour (#1432)
}

// One run under the plot's model: a box per segment (the belt's 4 x 2 slot cross-section, grown 1 cm), chevrons on top.
void DrawRun(const ConduitRun& run, Color fill, Color edge, bool cross) {
    constexpr float kPad = 0.01f;
    for (size_t i = 0; i + 1 < run.points.size(); ++i) {
        const CInt3 a = run.points[i], b = run.points[i + 1];
        if (run.kind == ConduitKind::Tube) { // a size x size box centred on the path, no chevrons
            if (a.x == b.x && a.z == b.z) {
                const int y0 = std::min(a.y, b.y), y1 = std::max(a.y, b.y);
                const Vector3 l{ (a.x - run.size / 2) * kSlotM - kPad, y0 * kSlotM + kPad, (a.z - run.size / 2) * kSlotM - kPad };
                const Vector3 h{ (a.x + run.size / 2) * kSlotM + kPad, (y1 + 1) * kSlotM + kPad, (a.z + run.size / 2) * kSlotM + kPad };
                Box(l, h, fill, edge, cross);
            } else {
                const int axis = a.x != b.x ? 0 : 2, across = axis == 0 ? 2 : 0;
                CInt3 lo = a, hi = a;
                Set(lo, axis, std::min(Get(a, axis), Get(b, axis)));
                Set(hi, axis, std::max(Get(a, axis), Get(b, axis)) + 1);
                Set(lo, across, Get(a, across) - run.size / 2);
                Set(hi, across, Get(a, across) + run.size / 2);
                lo.y = a.y - run.size / 2;
                hi.y = a.y + run.size / 2;
                const Vector3 l{ lo.x * kSlotM - kPad, lo.y * kSlotM + kPad, lo.z * kSlotM - kPad };
                const Vector3 h{ hi.x * kSlotM + kPad, hi.y * kSlotM + kPad, hi.z * kSlotM + kPad };
                Box(l, h, fill, edge, cross);
            }
            continue;
        }
        if (a.x == b.x && a.z == b.z) { // (#3997) a lift column: kBeltWidth x kBeltWidth in x and z, from the lower end to the upper
            const int y0 = std::min(a.y, b.y), y1 = std::max(a.y, b.y);
            const Vector3 l{ (a.x - kBeltWidth / 2) * kSlotM - kPad, y0 * kSlotM + kPad, (a.z - kBeltWidth / 2) * kSlotM - kPad };
            const Vector3 h{ (a.x + kBeltWidth / 2) * kSlotM + kPad, (y1 + 1) * kSlotM + kPad, (a.z + kBeltWidth / 2) * kSlotM + kPad };
            Box(l, h, fill, edge, cross);
            continue; // no chevrons on a column
        }
        const int axis = a.x != b.x ? 0 : 2, across = axis == 0 ? 2 : 0;
        CInt3 lo = a, hi = a;
        Set(lo, axis, std::min(Get(a, axis), Get(b, axis)));
        Set(hi, axis, std::max(Get(a, axis), Get(b, axis)) + 1);
        Set(lo, across, Get(a, across) - kBeltWidth / 2);
        Set(hi, across, Get(a, across) + kBeltWidth / 2);
        hi.y = a.y + kBeltHeight;
        const Vector3 l{ lo.x * kSlotM - kPad, lo.y * kSlotM + kPad, lo.z * kSlotM - kPad };
        const Vector3 h{ hi.x * kSlotM + kPad, (a.y + 1) * kSlotM + kPad, hi.z * kSlotM + kPad }; // the belt's own layer (items ride above)
        Box(l, h, fill, edge, cross);
        // Chevrons every half cell along the flow, on the belt's top.
        const int sign = Get(b, axis) > Get(a, axis) ? 1 : -1;
        const int len = std::abs(Get(b, axis) - Get(a, axis));
        for (int t = 2; t + 2 <= len; t += 4) {
            CInt3 c = a;
            Set(c, axis, Get(a, axis) + sign * t);
            auto at = [&](float along, float side) {
                Vector3 v{ (c.x + 0.5f) * kSlotM, h.y + 0.005f, (c.z + 0.5f) * kSlotM };
                (axis == 0 ? v.x : v.z) += along * kSlotM * sign;
                (across == 0 ? v.x : v.z) += side * kSlotM;
                return v;
            };
            DrawLine3D(at(-0.8f, -1.4f), at(0.8f, 0.0f), edge);
            DrawLine3D(at(0.8f, 0.0f), at(-0.8f, 1.4f), edge);
        }
    }
}

// (#2061) Where belts can meet a plot's machines: a plate on each outer machine face at the belt's height, so the player
// sees where to drag to. Faces a belt already ends at are left bare. Belt-tool only (build mode); in play, nothing.
void DrawPorts(const Plot& plot) {
    const Int3 out[4] = { { 0, 0, -1 }, { 1, 0, 0 }, { 0, 0, 1 }, { -1, 0, 0 } }; // BeltTool_Ports' faces: N E S W
    auto used = [&](CInt3 slot, int face) {
        const int axis = face % 2 ? 0 : 2;
        for (const ConduitRun& r : plot.belts)
            for (const CInt3& e : { r.points.front(), r.points.back() })
                if (FloorDiv8(e.x) == FloorDiv8(slot.x) && FloorDiv8(e.z) == FloorDiv8(slot.z) && FloorDiv8(e.y) == FloorDiv8(slot.y)
                    && (Get(e, axis) & 7) / 4 == (Get(slot, axis) & 7) / 4) return true; // the same cell, the same side of it
        return false;
    };
    constexpr float kOff = 0.02f, kDepth = 0.03f; // m: off the face (no z-fight), the plate's thickness
    for (const ConduitPortAt& p : BeltTool_Ports(plot)) {
        if (p.face < 0 || p.face > 3 || used(p.slot, p.face)) continue;
        const Int3 n = out[p.face];
        const CInt3 cell{ FloorDiv8(p.slot.x), FloorDiv8(p.slot.y), FloorDiv8(p.slot.z) };
        // The face plane, the face centre across (a belt's 4-slot width), the belt's 2-slot height from the cell floor.
        const float fx = n.x > 0 ? (cell.x + 1) * kCellSize : cell.x * kCellSize, fz = n.z > 0 ? (cell.z + 1) * kCellSize : cell.z * kCellSize;
        const float cx = (cell.x + 0.5f) * kCellSize, cz = (cell.z + 0.5f) * kCellSize, half = kBeltWidth / 2 * kSlotM;
        const float y0 = cell.y * kCellSize + 0.01f, y1 = y0 + kBeltHeight * kSlotM;
        Vector3 lo, hi;
        if (n.x != 0) { const float a = fx + n.x * kOff, b = a + n.x * kDepth; lo = { std::min(a, b), y0, cz - half }; hi = { std::max(a, b), y1, cz + half }; }
        else { const float a = fz + n.z * kOff, b = a + n.z * kDepth; lo = { cx - half, y0, std::min(a, b) }; hi = { cx + half, y1, std::max(a, b) }; }
        Box(lo, hi, Fade(Ui().info, 0.45f), Ui().info, false);
    }
}
} // namespace

void BeltTool_Draw3D(Scene& world) {
    if (!BeltTool_On() && !drag.bench && !benchShow) return;
    Planetoid* body = drag.bench ? planBody : benchShow ? benchShow : player.nearest;
    if (!body || !body->plots) return;
    auto under = [&](const Plot& p, const std::function<void()>& draw) {
        rlDrawRenderBatchActive();
        rlPushMatrix();
        rlMultMatrixf(MatrixToFloat(p.cellModel(*body, world.renderOrigin))); // plot coordinates in double (#271)
        rlDisableBackfaceCulling();
        rlDisableDepthMask();
        draw();
        rlDrawRenderBatchActive();
        rlEnableDepthMask();
        rlEnableBackfaceCulling();
        rlPopMatrix();
    };
    const Plot* hovered = hover.on ? hover.plot : nullptr;
    if (const Plot* portsOf = drag.on && planPlot ? planPlot : hovered) under(*portsOf, [&] { DrawPorts(*portsOf); });
    else if (benchShow) for (const auto& pl : benchShow->plots->plots) under(*pl, [&] { DrawPorts(*pl); }); // a bench: no aim
    // Laid belts draw themselves (#2053); only the one under the crosshair gets a box: LMB takes it up.
    if (hovered && hover.belt && !drag.on) {
        for (const ConduitRun& r : hovered->belts)
            if (r.id == hover.belt) under(*hovered, [&] { DrawRun(r, Fade(ORANGE, 0.35f), ORANGE, false); });
    }
    if (!drag.on && hovered) { // (#3064) a placed belt on the wrong side of a directed hatch stays laid, but draws red
        for (const ConduitRun& r : hovered->belts)
            if (!BeltTool_WrongSideWhy(*hovered, r).empty())
                under(*hovered, [&] { DrawRun(r, Fade(Ui().bad, 0.32f), Ui().bad, true); });
    }
    if (drag.on && planPlot && planned.points.size() >= 2) {
        const bool ok = plannedCheck.ok && plannedWrongSide.empty();
        under(*planPlot, [&] { DrawRun(planned, ok ? Fade(Ui().good, 0.30f) : Fade(Ui().bad, 0.32f), ok ? Ui().good : Ui().bad, !ok); });
    } else if (!drag.on && hover.on && !hover.belt) { // where a drag would start: one belt square
        under(*hover.plot, [&] {
            const Vector3 l{ (hover.slot.x - 2) * kSlotM, hover.slot.y * kSlotM + 0.01f, (hover.slot.z - 2) * kSlotM };
            const Vector3 h{ (hover.slot.x + 2) * kSlotM, (hover.slot.y + 1) * kSlotM + 0.01f, (hover.slot.z + 2) * kSlotM };
            Box(l, h, Fade(Ui().good, 0.25f), Ui().good, false);
        });
    }
}

void BeltTool_DrawHUD() {
    const int cx = GetScreenWidth() / 2;
    const char* item = "conveyor";
    if (const ConduitMaterial* mat = Conduit_Materials().find(TubeMode() ? kTubeMaterial : kBeltMaterial)) item = mat->item.c_str();
    const char* mode = BeltTool_ModeLabel(TubeMode());
    const char* line;
    Color col = SKYBLUE;
    if (drag.on && planned.points.size() >= 2) {
        const int cost = BeltTool_Cost(planned);
        std::string shown = TextFormat("%s  %.1f cells  (%d %s, have %d)%s%s", mode, Conduit_Length(planned) / 8.0f, cost, item, inventory.count(item),
                          plannedCheck.ok ? "" : "  -  ", plannedCheck.ok ? "" : plannedCheck.why.c_str());
        if (!plannedWrongSide.empty() && plannedCheck.ok) shown += "  -  " + plannedWrongSide; // (#3064) the run would place, but docks on the wrong side of a directed hatch
        if (!plannedCheck.ok || !plannedWrongSide.empty()) col = Ui().bad;
        line = shown.c_str(); // shown lives to the end of BeltTool_DrawHUD, past the DrawText calls below
    } else {
        line = TextFormat("%s  (1 %s a cell, have %d)", mode, item, inventory.count(item));
    }
    DrawText(line, cx - MeasureText(line, 22) / 2, GetScreenHeight() - 150, 22, col);
    DrawText(drag.on ? "release RMB lay   R corner   V reverse   LMB cancel"
             : TubeMode() ? "drag RMB lay a tube   RMB on a tube filter   LMB on a tube take it up   G leave"
                     : "drag RMB lay a belt   LMB on a belt take it up   Ctrl+wheel cell conveyor   G leave",
             10, GetScreenHeight() - 30, 20, Fade(RAYWHITE, 0.7f));
}

// ---------------------------------------------------------------------------------------------
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "multiblock.h"

TEST(BeltTool, RoutesStraightOrWithOneCorner) {
    EXPECT_TRUE(BeltTool_Route({ 0, 0, 0 }, { 0, 0, 0 }, true).empty());
    EXPECT_EQ(BeltTool_Route({ 0, 0, 4 }, { 20, 0, 4 }, true), (std::vector<CInt3>{ { 0, 0, 4 }, { 20, 0, 4 } }));
    EXPECT_EQ(BeltTool_Route({ 0, 0, 0 }, { 8, 0, 6 }, true), (std::vector<CInt3>{ { 0, 0, 0 }, { 8, 0, 0 }, { 8, 0, 6 } }));
    EXPECT_EQ(BeltTool_Route({ 0, 0, 0 }, { 8, 0, 6 }, false), (std::vector<CInt3>{ { 0, 0, 0 }, { 0, 0, 6 }, { 8, 0, 6 } }));
    EXPECT_EQ(BeltTool_Route({ 0, 8, 0 }, { 8, 0, 0 }, true), (std::vector<CInt3>{ { 0, 8, 0 }, { 8, 8, 0 } })) << "one floor layer: the start's";
}

namespace {
// Two chests (2 x 2 x 2 cells) on a plot floor of cubes (y -1, z -3 .. 5), at cells x 0 and x 6 (z 0).
struct TwoChests {
    Plot plot;
    int a = -1, b = -1, xa = 0, xb = 6;
    TwoChests() {
        for (int x = -2; x <= 10; ++x) for (int z = -3; z <= 5; ++z) plot.place({ PartType::Cube, { x, -1, z }, 0, 0 });
        a = plot.place({ PartType::Chest, { 0, 0, 0 }, 0 });
        b = plot.place({ PartType::Chest, { 6, 0, 0 }, 0 });
        while (plot.partAt({ xa + 1, 0, 0 }) == a) ++xa;
        while (xb > 0 && plot.partAt({ xb - 1, 0, 0 }) == b) --xb;
    }
};
}

TEST(BeltTool, EndsOnChestsSnapToTheirFacePorts) {
    TwoChests t;
    ASSERT_GE(t.a, 0); ASSERT_GE(t.b, 0);
    // Dragged from somewhere in A to somewhere in B, off the face centres: both ends move to the faces they cross.
    const std::vector<CInt3> pts = BeltTool_Plan(t.plot, { 2, 0, 2 }, { t.xb * 8 + 4, 0, 2 }, true);
    ASSERT_EQ(pts.size(), 2u);
    EXPECT_EQ(pts[0], (CInt3{ t.xa * 8 + 6, 0, 4 })) << "A's east face, the face centre across";
    EXPECT_EQ(pts[1], (CInt3{ t.xb * 8, 0, 4 })) << "B's west face";
    ConduitRun run; run.kind = ConduitKind::Belt; run.size = kBeltWidth; run.material = "basic"; run.points = pts;
    const ConduitPlaceResult res = BeltTool_Check(t.plot, run, nullptr);
    EXPECT_TRUE(res.ok) << res.why;
    EXPECT_EQ(res.portIdx.size(), 2u) << "both ends on a port";
    // Reversed (B to A): the same faces, the other way.
    const std::vector<CInt3> back = BeltTool_Plan(t.plot, { t.xb * 8 + 4, 0, 2 }, { 2, 0, 2 }, true);
    ASSERT_EQ(back.size(), 2u);
    EXPECT_EQ(back[0], (CInt3{ t.xb * 8, 0, 4 }));
    EXPECT_EQ(back[1], (CInt3{ t.xa * 8 + 6, 0, 4 }));
}

TEST(BeltTool, CheckRefusesFloatingCrossingAndPartCells) {
    TwoChests t;
    ConduitRun run; run.kind = ConduitKind::Belt; run.size = kBeltWidth; run.material = "basic";
    run.points = { { 0, 0, 24 }, { 40, 0, 24 } }; // z cells 2-3: on the cube floor, clear of the chests (z 0-1)
    EXPECT_TRUE(BeltTool_Check(t.plot, run, nullptr).ok);
    run.points = { { 0, 0, 56 }, { 40, 0, 56 } }; // z cell 7: past the floor's edge (z 5), nothing under it
    EXPECT_FALSE(BeltTool_Check(t.plot, run, nullptr).ok);
    EXPECT_TRUE(BeltTool_Check(t.plot, run, [](CInt3 c) { return c.y < 0; }).ok) << "the ground under it holds it up";
    run.points = { { 0, 8, 24 }, { 40, 8, 24 } }; // one layer up: nothing under it but air
    EXPECT_FALSE(BeltTool_Check(t.plot, run, nullptr).ok);
    run.points = { { -8, 0, 4 }, { 40, 0, 4 } }; // straight through chest A
    EXPECT_FALSE(BeltTool_Check(t.plot, run, nullptr).ok);
    ConduitRun laid; laid.material = "basic"; laid.points = { { 0, 0, 24 }, { 40, 0, 24 } };
    const int id = t.plot.addBelt(laid);
    ASSERT_GT(id, 0);
    run.points = { { 20, 0, 8 }, { 20, 0, 40 } }; // across the laid belt's middle
    EXPECT_FALSE(BeltTool_Check(t.plot, run, nullptr).ok);
    run.points = { { 20, 0, 8 }, { 20, 0, 24 } }; // ending on its centreline: merges into it
    const ConduitPlaceResult merge = BeltTool_Check(t.plot, run, nullptr);
    EXPECT_TRUE(merge.ok) << merge.why;
    EXPECT_EQ(merge.joinsRuns, std::vector<int>{ id });
    EXPECT_EQ(BeltTool_RunAt(t.plot, { 20, 0, 24 }), id);
    EXPECT_EQ(BeltTool_RunAt(t.plot, { 20, 0, 32 }), 0);
    run.points = { { 0, 0, -16 }, { 400, 0, -16 } };
    EXPECT_FALSE(BeltTool_Check(t.plot, run, [](CInt3 c) { return c.y < 0; }).ok) << "longer than 32 cells";
}

TEST(BeltTool, LiftRoutesKeepTheRaisedEnd) {
    int fa = 0, la = 0;
    EXPECT_EQ(BeltTool_Route({ 24, 0, 24 }, { 24, 8, 24 }, true, &fa, &la, true), (std::vector<CInt3>{ { 24, 0, 24 }, { 24, 8, 24 } }));
    EXPECT_EQ(fa, 1);
    EXPECT_EQ(la, 1);
    EXPECT_EQ(BeltTool_Route({ 0, 0, 24 }, { 24, 8, 24 }, true, nullptr, nullptr, true), (std::vector<CInt3>{ { 0, 0, 24 }, { 24, 0, 24 }, { 24, 8, 24 } }));
    EXPECT_EQ(BeltTool_Route({ 0, 0, 24 }, { 24, 8, 24 }, true), (std::vector<CInt3>{ { 0, 0, 24 }, { 24, 0, 24 } })); // without the flag: the old flattening
}

// (#3997) A lift whose end differs in both x and z: two horizontal segments, then the climb. The old 3-point
// route ended diagonal and Conduit_ValidRun refused it.
TEST(BeltTool, LiftRouteTurnsInBothAxesThenClimbs) {
    int fa = 0, la = 0;
    EXPECT_EQ(BeltTool_Route({ 0, 0, 24 }, { 24, 8, 40 }, true, &fa, &la, true),
              (std::vector<CInt3>{ { 0, 0, 24 }, { 24, 0, 24 }, { 24, 0, 40 }, { 24, 8, 40 } }));
    EXPECT_EQ(fa, 0);
    EXPECT_EQ(la, 1);
    EXPECT_EQ(BeltTool_Route({ 0, 0, 24 }, { 24, 8, 40 }, false, nullptr, nullptr, true),
              (std::vector<CInt3>{ { 0, 0, 24 }, { 0, 0, 40 }, { 24, 0, 40 }, { 24, 8, 40 } }));
    EXPECT_EQ(BeltTool_Route({ 0, 0, 24 }, { 24, -8, 40 }, true, nullptr, nullptr, true),
              (std::vector<CInt3>{ { 0, 0, 24 }, { 24, 0, 24 }, { 24, 0, 40 }, { 24, -8, 40 } }));
    ConduitRun run; run.kind = ConduitKind::Belt; run.size = kBeltWidth; run.material = "basic";
    run.points = BeltTool_Route({ 0, 0, 24 }, { 24, 8, 40 }, true, nullptr, nullptr, true);
    std::string why;
    EXPECT_TRUE(Conduit_ValidRun(run, &why)) << why;
}

TEST(BeltTool, LiftCheckValidatesRaisedAndRefusesLowered) {
    TwoChests t;
    ConduitRun run; run.kind = ConduitKind::Belt; run.size = kBeltWidth; run.material = "basic";
    run.points = BeltTool_Plan(t.plot, { 0, 0, 24 }, { 24, 8, 24 }, true, true);
    ASSERT_EQ(run.points.size(), 3u);
    EXPECT_EQ(run.points.back(), (CInt3{ 24, 8, 24 })) << "the free end one cell (8 slots) up";
    const ConduitPlaceResult up = BeltTool_Check(t.plot, run, nullptr);
    EXPECT_TRUE(up.ok) << up.why; // the cube floor supports the lowest cell
    run.points = BeltTool_Plan(t.plot, { 0, 0, 24 }, { 24, -8, 24 }, true, true);
    ASSERT_EQ(run.points.size(), 3u);
    const ConduitPlaceResult down = BeltTool_Check(t.plot, run, nullptr);
    EXPECT_FALSE(down.ok) << "lowered below the cube floor: nothing supports it";
}

// (#3997) A lift drag started inside chest A: the start snaps to A's east face and the run places; off a
// machine, unchanged.
TEST(BeltTool, LiftStartOnAChestSnapsToItsFace) {
    TwoChests t;
    const std::vector<CInt3> pts = BeltTool_Plan(t.plot, { 4, 0, 4 }, { 24, 8, 4 }, true, true);
    EXPECT_EQ(pts, (std::vector<CInt3>{ { 14, 0, 4 }, { 24, 0, 4 }, { 24, 8, 4 } }));
    ConduitRun run; run.kind = ConduitKind::Belt; run.size = kBeltWidth; run.material = "basic"; run.points = pts;
    const ConduitPlaceResult res = BeltTool_Check(t.plot, run, nullptr);
    EXPECT_TRUE(res.ok) << res.why;
    EXPECT_EQ(res.portIdx.size(), 1u) << "the snapped start docks on chest A's east face; the lifted end docks nowhere";
    EXPECT_EQ(BeltTool_Plan(t.plot, { 20, 0, 4 }, { 24, 8, 4 }, true, true),
              (std::vector<CInt3>{ { 20, 0, 4 }, { 24, 0, 4 }, { 24, 8, 4 } }));
}

// (#3997 step 2b) The bare wheel during a drag: one cell per click, clamped to +-8; the plan keeps the raised end.
TEST(BeltTool, WheelLiftMovesThePlannedEnd) {
    TwoChests t;
    Planetoid body("test", DVec3{}, std::make_shared<EmptyField>(64.0f), 64.0f);
    buildTool.variant = 0; // belt mode, not tube
    BeltTool_BenchDrag(&body, &t.plot, { 0, 0, 24 }, { 24, 0, 24 }, true);
    drag.lift = 0;
    WheelLift(1.0f);
    EXPECT_EQ(drag.lift, 1);
    WheelLift(1.0f); WheelLift(-1.0f);
    EXPECT_EQ(drag.lift, 1);
    for (int i = 0; i < 12; ++i) WheelLift(-1.0f);
    EXPECT_EQ(drag.lift, -8) << "clamped at -8 cells";
    for (int i = 0; i < 20; ++i) WheelLift(1.0f);
    EXPECT_EQ(drag.lift, 8) << "clamped at +8 cells";
    // The end the drag plans: the start's layer plus the lift, kept by the plan (BeltTool_Plan's lift flag).
    drag.lift = 1;
    drag.b = { 24, LiftEndY(), 24 };
    Replan();
    ASSERT_EQ(BeltTool_Planned().points.size(), 3u) << "along x, then up the column";
    EXPECT_EQ(BeltTool_Planned().points.back(), (CInt3{ 24, 8, 24 }));
    drag.lift = 0;
    drag.b = { 24, LiftEndY(), 24 };
    Replan();
    EXPECT_EQ(BeltTool_Planned().points.back(), (CInt3{ 24, 0, 24 })) << "no lift: the old flat run";
    BeltTool_ForgetWorld();
}

// (#1695) TwoChests (548-561) floors cells x -2..10, z -3..5 with Cubes at y -1. The tube row at z 56 (cells z 6-7)
// clears the cubes; on a floored cell a tube's size-2 block reaches the cell under its centreline (slots y -1,0) and
// its y=-1 slot grazes the solid cell's top layer, which Conduit_CheckPlace exempts for tubes (#1695). The belt row
// at z 40 (cells z 4-5) sits ON the floor: a belt's floor layer needs the solid cell under it. EmptyField is below
// ISO_LEVEL everywhere: BeltTool_Ground is false everywhere.
TEST(BeltTool, TubeModePlacesTubeRunsAndBeltModeStillPlacesBelts) {
    Planetoid body("test", DVec3{}, std::make_shared<EmptyField>(64.0f), 64.0f);
    TwoChests t;
    buildTool.active = true; buildTool.part = (int)PartType::Conveyor; buildTool.variant = kTubeVariant;
    ConduitRun run; run.points = { { 0, 0, 56 }, { 40, 0, 56 } }; std::string why;
    ASSERT_TRUE(BeltTool_Place(body, t.plot, run, false, &why)) << why;
    ASSERT_EQ(t.plot.belts.size(), 1u);
    EXPECT_EQ(t.plot.belts[0].kind, ConduitKind::Tube);
    EXPECT_EQ(t.plot.belts[0].size, kTubeWidth);
    EXPECT_EQ(t.plot.belts[0].material, kTubeMaterial);
    buildTool.variant = 0;
    ConduitRun belt; belt.points = { { 0, 0, 40 }, { 40, 0, 40 } };
    ASSERT_TRUE(BeltTool_Place(body, t.plot, belt, false, &why)) << why;
    ASSERT_EQ(t.plot.belts.size(), 2u);
    EXPECT_EQ(t.plot.belts[1].kind, ConduitKind::Belt);
    EXPECT_EQ(t.plot.belts[1].size, kBeltWidth);
    EXPECT_EQ(t.plot.belts[1].material, kBeltMaterial);
    buildTool.active = false; buildTool.part = 0; buildTool.variant = 0;
    BeltTool_ForgetWorld();
}

TEST(BeltTool, TubePlaceRaisesFloorDragOneSlotAboveTheFloorLayer) { // (#5387) BeltTool_Place raises a floor-layer tube by 1 slot; a belt stays at floor level
    Planetoid body("test", DVec3{}, std::make_shared<EmptyField>(64.0f), 64.0f);
    TwoChests t;
    buildTool.active = true; buildTool.part = (int)PartType::Conveyor; buildTool.variant = kTubeVariant;
    ConduitRun run; run.points = { { 0, 0, 56 }, { 40, 0, 56 } }; std::string why;
    ASSERT_TRUE(BeltTool_Place(body, t.plot, run, false, &why)) << why;
    ASSERT_EQ(t.plot.belts.size(), 1u);
    for (const CInt3& p : t.plot.belts[0].points) EXPECT_EQ(p.y, 1) << "a floor-dragged tube sits one slot above the floor layer";
    buildTool.variant = 0;
    ConduitRun belt; belt.points = { { 0, 0, 40 }, { 40, 0, 40 } };
    ASSERT_TRUE(BeltTool_Place(body, t.plot, belt, false, &why)) << why;
    ASSERT_EQ(t.plot.belts.size(), 2u);
    for (const CInt3& p : t.plot.belts[1].points) EXPECT_EQ(p.y, 0) << "a belt stays on the floor layer";
    buildTool.active = false; buildTool.part = 0; buildTool.variant = 0;
    BeltTool_ForgetWorld();
}
// (#1695) Tube mode plans a tube run for the drag ghost; belt mode still plans a belt run.
TEST(BeltTool, TubeModePlansATubeRunForTheDragGhost) {
    Planetoid body("test", DVec3{}, std::make_shared<EmptyField>(64.0f), 64.0f);
    TwoChests t;
    buildTool.active = true; buildTool.part = (int)PartType::Conveyor; buildTool.variant = kTubeVariant;
    BeltTool_BenchDrag(&body, &t.plot, { 0, 0, 56 }, { 40, 0, 56 }, true);
    EXPECT_EQ(BeltTool_Planned().kind, ConduitKind::Tube);
    EXPECT_EQ(BeltTool_Planned().size, kTubeWidth);
    EXPECT_EQ(BeltTool_Planned().material, kTubeMaterial);
    EXPECT_TRUE(BeltTool_PlannedCheck().ok) << BeltTool_PlannedCheck().why;
    buildTool.variant = 0;
    BeltTool_BenchDrag(&body, &t.plot, { 0, 0, 40 }, { 40, 0, 40 }, true);
    EXPECT_EQ(BeltTool_Planned().kind, ConduitKind::Belt);
    EXPECT_EQ(BeltTool_Planned().size, kBeltWidth);
    EXPECT_EQ(BeltTool_Planned().material, kBeltMaterial);
    EXPECT_TRUE(BeltTool_PlannedCheck().ok) << BeltTool_PlannedCheck().why;
    buildTool.active = false; buildTool.part = 0; buildTool.variant = 0;
    BeltTool_ForgetWorld();
}

TEST(BeltTool, TubeGhostPlansOneSlotAboveTheFloorLayer) { // (#5387) the drag ghost plans a floor-layer tube one slot up; a belt ghost stays at floor level
    Planetoid body("test", DVec3{}, std::make_shared<EmptyField>(64.0f), 64.0f);
    TwoChests t;
    buildTool.active = true; buildTool.part = (int)PartType::Conveyor; buildTool.variant = kTubeVariant;
    BeltTool_BenchDrag(&body, &t.plot, { 0, 0, 56 }, { 40, 0, 56 }, true);
    EXPECT_EQ(BeltTool_Planned().kind, ConduitKind::Tube);
    ASSERT_GE(BeltTool_Planned().points.size(), 2u);
    for (const CInt3& p : BeltTool_Planned().points) EXPECT_EQ(p.y, 1) << "the ghost tube sits one slot above the floor layer";
    EXPECT_TRUE(BeltTool_PlannedCheck().ok) << BeltTool_PlannedCheck().why;
    buildTool.variant = 0;
    BeltTool_BenchDrag(&body, &t.plot, { 0, 0, 40 }, { 40, 0, 40 }, true);
    ASSERT_GE(BeltTool_Planned().points.size(), 2u);
    for (const CInt3& p : BeltTool_Planned().points) EXPECT_EQ(p.y, 0) << "the ghost belt stays on the floor layer";
    buildTool.active = false; buildTool.part = 0; buildTool.variant = 0;
    BeltTool_ForgetWorld();
}
// (#1695) The HUD's mode word.
TEST(BeltTool, ModeLabelSaysTubeOnlyInTubeMode) {
    EXPECT_EQ(std::string(BeltTool_ModeLabel(true)), "TUBE");
    EXPECT_EQ(std::string(BeltTool_ModeLabel(false)), "BELT");
}

// (#3997) a belt run crosses a Cube wall (blocked on base); a machine still blocks.
TEST(BeltTool, WallCellsPassThroughForBeltRuns) {
    TwoChests t;
    for (int y = 0; y <= 1; ++y) ASSERT_GE(t.plot.place({ PartType::Cube, { 4, y, 3 }, 0, 0 }), 0); // a two-cell wall at cell (4, 3)
    ConduitRun run; run.kind = ConduitKind::Belt; run.size = kBeltWidth; run.material = "basic";
    run.points = { { 0, 0, 24 }, { 40, 0, 24 } }; // x 0..5 at z slot 24, through the wall
    const ConduitPlaceResult res = BeltTool_Check(t.plot, run, nullptr);
    EXPECT_TRUE(res.ok) << res.why;
    run.points = { { -8, 0, 4 }, { 40, 0, 4 } }; // straight through chest A: a machine still blocks
    EXPECT_FALSE(BeltTool_Check(t.plot, run, nullptr).ok);
}

// (#1695) A right button that hardly moved is a click (the tube filter), a real drag still lays.
TEST(BeltTool, AClickIsNotADrag) {
    EXPECT_TRUE(BeltTool_IsClick({ 8, 0, 4 }, { 8, 0, 4 }, 0));
    EXPECT_TRUE(BeltTool_IsClick({ 8, 0, 4 }, { 10, 0, 2 }, 0)) << "a slot step of jitter";
    EXPECT_FALSE(BeltTool_IsClick({ 8, 0, 4 }, { 12, 0, 4 }, 0));
    EXPECT_FALSE(BeltTool_IsClick({ 8, 0, 4 }, { 8, 0, 4 }, 1)) << "the wheel lifted the end";
}

// (#1695) The filter request's host checks.
TEST(TubeFilter, TheRequestIsChecked) {
    ASSERT_TRUE(itemDB.load("resources/data/items.txt", "resources/data/recipes.txt")); // the check knows items
    Plot plot;
    plot.east = { 1, 0, 0 }; plot.up = { 0, 1, 0 }; plot.north = { 0, 0, 1 }; // a bare Plot's axes are unset; the reach points need them
    ConduitRun tube; tube.kind = ConduitKind::Tube; tube.size = kTubeWidth; tube.material = kTubeMaterial; tube.points = { { 0, 0, 4 }, { 80, 0, 4 } };
    ConduitRun belt; belt.material = kBeltMaterial; belt.points = { { 0, 0, 40 }, { 80, 0, 40 } };
    const int t = plot.addRun(tube), b = plot.addBelt(belt);
    ASSERT_GT(t, 0);
    ASSERT_GT(b, 0);
    const auto near = [](Vector3) { return true; };
    const auto never = [](Vector3) { return false; };
    NetPartRefusal why = NetPartRefusal::Count;
    EXPECT_TRUE(TubeFilter_Check(plot, t, { "stone", "sand" }, near, nullptr, &why));
    EXPECT_TRUE(TubeFilter_Check(plot, t, {}, near, never, &why)) << "empty: any item";
    EXPECT_FALSE(TubeFilter_Check(plot, t + 100, {}, near, nullptr, &why));
    EXPECT_EQ(why, NetPartRefusal::NoPart);
    EXPECT_FALSE(TubeFilter_Check(plot, b, {}, near, nullptr, &why)) << "a belt has no filter";
    EXPECT_EQ(why, NetPartRefusal::NoPart);
    EXPECT_FALSE(TubeFilter_Check(plot, t, { "no_such_item" }, near, nullptr, &why));
    EXPECT_EQ(why, NetPartRefusal::Kind);
    EXPECT_FALSE(TubeFilter_Check(plot, t, { "stone", "stone" }, near, nullptr, &why));
    EXPECT_FALSE(TubeFilter_Check(plot, t, std::vector<std::string>(kTubeFilterMax + 1, "stone"), near, nullptr, &why));
    EXPECT_FALSE(TubeFilter_Check(plot, t, {}, never, nullptr, &why));
    EXPECT_EQ(why, NetPartRefusal::Reach);
    EXPECT_FALSE(TubeFilter_Check(plot, t, {}, near, near, &why));
    EXPECT_EQ(why, NetPartRefusal::Claim);
    // Claimed only at the far end, the player at the near one, outside the claim.
    const float mid = plot.toBody({ 40 * kCellSize / 8.0f, 0.0f, 4 * kCellSize / 8.0f }).x;
    const float nearX = plot.toBody({ 0.0f, 0.0f, 4 * kCellSize / 8.0f }).x;
    const float farX = plot.toBody({ 80 * kCellSize / 8.0f, 0.0f, 4 * kCellSize / 8.0f }).x;
    ASSERT_NE(nearX, farX);
    const auto atNear = [&](Vector3 at) { return std::fabs(at.x - nearX) < std::fabs(at.x - mid); };
    const auto atFar = [&](Vector3 at) { return std::fabs(at.x - farX) < 0.01f; };
    EXPECT_TRUE(TubeFilter_Check(plot, t, {}, atNear, nullptr, &why));
    why = NetPartRefusal::Count;
    EXPECT_FALSE(TubeFilter_Check(plot, t, {}, atNear, atFar, &why));
    EXPECT_EQ(why, NetPartRefusal::Claim);
    int asked = 0; // only the far end in reach (the 11th point of a 10-cell run): still in reach
    EXPECT_TRUE(TubeFilter_Check(plot, t, {}, [&](Vector3) { return ++asked == 11; }, nullptr, &why));
    const unsigned before = plot.version;
    EXPECT_TRUE(plot.setRunFilter(t, { "stone" }));
    EXPECT_GT(plot.version, before) << "the factory takes the new layout";
    EXPECT_FALSE(plot.setRunFilter(b, { "stone" }));
}

// (#1695) The tube item arms the tool even when the wheel turned belt mode off.
TEST(BeltTool, TubeItemArmsTheToolEvenWithBeltModeOff) {
    Planetoid body("test", DVec3{}, std::make_shared<EmptyField>(64.0f), 64.0f);
    TwoChests t;
    beltMode = false;
    buildTool.active = true; buildTool.part = (int)PartType::Conveyor; buildTool.variant = kTubeVariant;
    EXPECT_TRUE(BeltTool_On()) << "the tube item arms the tool even with belt mode off";
    ConduitRun run; run.points = { { 0, 0, 56 }, { 40, 0, 56 } }; std::string why;
    ASSERT_TRUE(BeltTool_Place(body, t.plot, run, false, &why)) << why;
    ASSERT_EQ(t.plot.belts.size(), 1u);
    EXPECT_EQ(t.plot.belts[0].kind, ConduitKind::Tube);
    EXPECT_EQ(t.plot.belts[0].size, kTubeWidth);
    EXPECT_EQ(t.plot.belts[0].material, kTubeMaterial);
    buildTool.variant = 0;
    EXPECT_FALSE(BeltTool_On()) << "with belt mode off the conveyor item still places one cell conveyor";
    beltMode = true;
    EXPECT_TRUE(BeltTool_On());
    buildTool.active = false; buildTool.part = 0; buildTool.variant = 0; beltMode = true;
    BeltTool_ForgetWorld();
}

// (#3063) An energy hatch: a PowerIn port on each of its six faces, not the default item-side four.
TEST(BeltTool, EnergyHatchDeclaresPowerPorts) {
    PartType t = PartType::Count;
    int material = -1;
    ASSERT_TRUE(Multiblock_ItemPart("lv_energy_hatch", t, material)) << "the multiblock catalog names the hatch";
    ASSERT_EQ(t, PartType::MbHatch);
    Plot plot;
    Part hatch;
    hatch.type = PartType::MbHatch;
    hatch.origin = Int3{ 0, 0, 0 };
    hatch.orient = 0;
    hatch.material = (uint8_t)material;
    ASSERT_GE(plot.place(hatch), 0) << "a bare plot holds the one-cell hatch";
    const std::vector<ConduitPortAt> ports = BeltTool_Ports(plot);
    ASSERT_EQ(ports.size(), 6u) << "an energy hatch has a port on each of its six faces";
    for (const ConduitPortAt& p : ports) EXPECT_EQ(p.kind, ConduitPortKind::PowerIn);
}

// (#3064) Item hatches' four side ports are directed by kind; a chest's default ports are not.
TEST(BeltTool, HatchPortsDirected) {
    for (const auto& [item, kind] : { std::pair{"item_in_hatch", ConduitPortKind::ItemIn}, { "item_out_hatch", ConduitPortKind::ItemOut } }) {
        PartType t = PartType::Count;
        int material = -1;
        ASSERT_TRUE(Multiblock_ItemPart(item, t, material)) << "the multiblock catalog names the hatch";
        ASSERT_EQ(t, PartType::MbHatch);
        Plot plot;
        Part hatch;
        hatch.type = PartType::MbHatch;
        hatch.origin = Int3{ 0, 0, 0 };
        hatch.orient = 0;
        hatch.material = (uint8_t)material;
        ASSERT_GE(plot.place(hatch), 0) << "a bare plot holds the one-cell hatch";
        const std::vector<ConduitPortAt> ports = BeltTool_Ports(plot);
        ASSERT_EQ(ports.size(), 4u) << item << ": an item hatch has a port on each of its four side faces";
        for (const ConduitPortAt& p : ports) {
            EXPECT_TRUE(p.directed) << item << " ports gate by direction";
            EXPECT_EQ(p.kind, kind);
        }
    }
    Plot chestPlot;
    ASSERT_GE(chestPlot.place({ PartType::Chest, { 0, 0, 0 }, 0 }), 0);
    for (const ConduitPortAt& p : BeltTool_Ports(chestPlot))
        EXPECT_FALSE(p.directed) << "a chest's default ports stay ungated";
    // Rotated: the first orient with a non-zero facing still gives four directed ports of the hatch kind.
    PartType t = PartType::Count;
    int material = -1;
    ASSERT_TRUE(Multiblock_ItemPart("item_in_hatch", t, material));
    int orient = 0;
    for (; orient < 24; ++orient) if (PartFacing((uint8_t)orient) != 0) break;
    ASSERT_LT(orient, 24) << "some orient has a non-zero facing";
    Plot rotated;
    Part hatch;
    hatch.type = PartType::MbHatch;
    hatch.origin = Int3{ 0, 0, 0 };
    hatch.orient = (uint8_t)orient;
    hatch.material = (uint8_t)material;
    ASSERT_GE(rotated.place(hatch), 0);
    const std::vector<ConduitPortAt> ports = BeltTool_Ports(rotated);
    ASSERT_EQ(ports.size(), 4u);
    for (const ConduitPortAt& p : ports) {
        EXPECT_TRUE(p.directed);
        EXPECT_EQ(p.kind, ConduitPortKind::ItemIn);
    }
}

// (#3064) A planned run on the wrong side of a hatch names the reason; the right side is silent.
TEST(BeltTool, WrongSidePlannedStatus) {
    auto makeRun = [](CInt3 a, CInt3 b) {
        ConduitRun run; run.kind = ConduitKind::Belt; run.size = kBeltWidth; run.material = "basic"; run.points = { a, b }; return run;
    };
    auto hatchPlot = [](const char* item) -> Plot {
        PartType t = PartType::Count; int material = -1;
        Plot plot;
        if (!Multiblock_ItemPart(item, t, material)) return plot; // the caller's EXPECTs fail on the empty plot
        Part hatch;
        hatch.type = PartType::MbHatch;
        hatch.origin = Int3{ 0, 0, 0 };
        hatch.orient = 0;
        hatch.material = (uint8_t)material;
        plot.place(hatch);
        return plot;
    };
    auto docked = [](const Plot& plot, const ConduitRun& run) { // the docked end, as BeltTool_WrongSideWhy would find it
        const std::vector<ConduitPortAt> ports = BeltTool_Ports(plot);
        for (const ConduitPortAt& p : ports)
            if (Conduit_EndAtPort(run, run.points.front(), run.points[1], p) || Conduit_EndAtPort(run, run.points.back(), run.points[run.points.size() - 2], p)) return true;
        return false;
    };
    Plot inPlot = hatchPlot("item_in_hatch");
    const ConduitRun wrong = makeRun({ 6, 0, 4 }, { -6, 0, 4 });
    EXPECT_TRUE(docked(inPlot, wrong)) << "the run docks at the hatch";
    EXPECT_EQ(BeltTool_WrongSideWhy(inPlot, wrong), "wrong side: this hatch only takes in");
    const ConduitRun right = makeRun({ -6, 0, 4 }, { 6, 0, 4 });
    EXPECT_TRUE(docked(inPlot, right)) << "the reversed run docks at the hatch";
    EXPECT_EQ(BeltTool_WrongSideWhy(inPlot, right), "");
    Plot outPlot = hatchPlot("item_out_hatch");
    EXPECT_TRUE(docked(outPlot, right)) << "the run docks at the hatch";
    EXPECT_EQ(BeltTool_WrongSideWhy(outPlot, right), "wrong side: this hatch only gives out");
}

// (#3064) Placed (in plot.belts) wrong-side runs are flagged for the red overlay; sink-end runs are not.
TEST(BeltTool, WrongSidePlacedEnds) {
    PartType t = PartType::Count;
    int material = -1;
    ASSERT_TRUE(Multiblock_ItemPart("item_in_hatch", t, material));
    auto makeRun = [](CInt3 a, CInt3 b) {
        ConduitRun run; run.kind = ConduitKind::Belt; run.size = kBeltWidth; run.material = "basic"; run.points = { a, b }; return run;
    };
    Plot plot;
    Part hatch;
    hatch.type = PartType::MbHatch;
    hatch.origin = Int3{ 0, 0, 0 };
    hatch.orient = 0;
    hatch.material = (uint8_t)material;
    ASSERT_GE(plot.place(hatch), 0);
    plot.belts = { makeRun({ 6, 0, 4 }, { -6, 0, 4 }) };
    EXPECT_FALSE(BeltTool_WrongSideWhy(plot, plot.belts[0]).empty()) << "load end on the hatch";
    plot.belts = { makeRun({ -6, 0, 4 }, { 6, 0, 4 }) };
    EXPECT_EQ(BeltTool_WrongSideWhy(plot, plot.belts[0]), "") << "sink end on the hatch";
}

#endif
