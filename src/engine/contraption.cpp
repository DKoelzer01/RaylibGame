// (#3839) Contraption core: what a piston lifts, the move itself, and its save records.
#include "contraption.h"

#include <algorithm>
#include <cmath>
#include <memory>
#include <sstream>
#include <tuple>
#include <vector>

#include "deposits.h"
#include "factory.h"
#include "multiblock.h"
#include "net.h"
#include "netid.h"
#include "player.h"
#include "plots.h"
#include "scene.h"
#include "voxel.h"
#include "worldtypes.h"

#include <raymath.h> // after raylib.h (plots.h)

namespace {

// (#3839) A part conducts the walk when every cell of its footprint is full: shapes that only fill
// part of a cell keep their neighbour's face, so the walk stops at them (plots.cpp PartCells).
bool Conducts(const Part& p) {
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(p, fp);
    if (fp.empty()) return false;
    for (const auto& c : fp) if (!c.second.full) return false;
    return true;
}

// (#3839 C1d) The piston's facing: its local +z through Orientation(p.orient) (row-major, v'=M v),
// the image of +z being column 2. Writes the plot axis (0/1/2) and its sign (+1/-1).
void PistonFacing(const Part& p, int& axis, int& dir) {
    const int* M = Orientation(p.orient);
    const int v[3] = { M[2], M[5], M[8] };
    int found = -1, sign = 1, nz = 0;
    for (int i = 0; i < 3; ++i) if (v[i]) { ++nz; found = i; sign = v[i] > 0 ? 1 : -1; }
    if (nz == 1) { axis = found; dir = sign; } else { axis = 1; dir = 1; }
}

// (#3839 C1d) True when a face-neighbour of any cell of the anchor's footprint is a rotation part.
bool PistonPowered(const Plot& pl, int anchor) {
    if (anchor < 0 || anchor >= (int)pl.parts.size() || pl.parts[anchor].type == PartType::Count) return false;
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(pl.parts[anchor], fp);
    static const Int3 dirs[6] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
    for (const auto& cell : fp)
        for (const Int3& d : dirs) {
            const int n = pl.partAt({ cell.first.x + d.x, cell.first.y + d.y, cell.first.z + d.z });
            if (n >= 0 && n < (int)pl.parts.size() && pl.parts[n].type != PartType::Count && IsRotationPart(pl.parts[n].type)) return true;
        }
    return false;
}

} // namespace

std::vector<int> ConnectedParts(const Plot& pl, int anchor, std::initializer_list<int> axes, int never) {
    std::vector<int> out;
    if (anchor < 0 || anchor >= (int)pl.parts.size() || pl.parts[anchor].type == PartType::Count) return out;
    std::vector<char> seen(pl.parts.size(), 0); // one slot per part index
    std::vector<int> queue{ anchor };
    seen[anchor] = 1;
    if (never >= 0 && never < (int)seen.size()) seen[never] = 1;
    out.push_back(anchor);
    for (size_t head = 0; head < queue.size(); ++head) {
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(pl.parts[queue[head]], fp);
        for (const auto& cell : fp)
            for (int axis : axes) {
                if (axis < 0 || axis > 2) continue;
                for (int s = -1; s <= 1; s += 2) {
                    const Int3 dir = axis == 0 ? Int3{ s, 0, 0 } : (axis == 1 ? Int3{ 0, s, 0 } : Int3{ 0, 0, s });
                    const int next = pl.partAt({ cell.first.x + dir.x, cell.first.y + dir.y, cell.first.z + dir.z });
                    if (next < 0 || seen[next]) continue;
                    seen[next] = 1;
                    if (pl.parts[next].type == PartType::Count || !Conducts(pl.parts[next])) continue; // stops here
                    out.push_back(next);
                    queue.push_back(next);
                }
            }
    }
    std::sort(out.begin(), out.end());
    return out;
}

static std::vector<Contraption> gContraptions; // (#3839) the registered drives, in key order

namespace {

std::vector<std::unique_ptr<Planetoid>> gPendingBodies; // loaded lifted bodies, until Contraption_LoadDone

auto Key(const Contraption& c) { return std::make_tuple(c.netId, c.plotId, c.anchor); }

Int3 AxisStep(int axis, int n) { return axis == 0 ? Int3{ n, 0, 0 } : (axis == 1 ? Int3{ 0, n, 0 } : Int3{ 0, 0, n }); }
Vector3 AxisVec(int axis, float n) { return axis == 0 ? Vector3{ n, 0, 0 } : (axis == 1 ? Vector3{ 0, n, 0 } : Vector3{ 0, 0, n }); }

void Insert(const Contraption& c) {
    auto it = std::lower_bound(gContraptions.begin(), gContraptions.end(), c, [](const Contraption& a, const Contraption& b) { return Key(a) < Key(b); });
    if (it != gContraptions.end() && Key(*it) == Key(c)) *it = c;
    else gContraptions.insert(it, c);
}

// The cells of these parts, in the plot's cell space.
std::vector<Int3> CellsOf(const Plot& pl, const std::vector<int>& parts) {
    std::vector<Int3> out;
    std::vector<std::pair<Int3, CellShape>> fp;
    for (int i : parts) {
        Plot::Footprint(pl.parts[i], fp);
        for (const auto& c : fp) out.push_back(c.first);
    }
    return out;
}

bool Solid(const Planetoid& body, Vector3 local) { return body.densityAt(local) >= ISO_LEVEL; }

// (#3839) The local player's capsule against one plot cell box [lo, lo + 0.5]^3, both in plot metres.
bool CapsuleTouches(Vector3 feet, Vector3 lo) {
    const float r = player.radius, h = player.height;
    const Vector3 hi = { lo.x + kCellSize, lo.y + kCellSize, lo.z + kCellSize };
    const float dx = std::max({ lo.x - feet.x, 0.0f, feet.x - hi.x });
    const float dz = std::max({ lo.z - feet.z, 0.0f, feet.z - hi.z });
    const float dy = std::max({ lo.y - (feet.y + h - r), 0.0f, (feet.y + r) - hi.y });
    const float reach = r + 0.02f; // touching stops it: a body is never pushed into the player, or the player by it
    return dx * dx + dy * dy + dz * dz < reach * reach;
}

// (#3839) Would the body be in something with its cells `offset` units along the axis from `cells` (the lift pose)?
// `own` is the plot the drive stands on; `ignore` marks the parts in it that are the body itself (before the lift).
// `self` is the body's own netId (0 before the lift). `terrainAndPlots` false: only the player (landing).
bool Blocked(Scene& world, const Planetoid& parent, const Plot& own, const std::vector<Int3>& cells, const std::vector<char>& ignore,
             uint64_t self, int axis, int offset, int sign) {
    const int lo = (int)std::floor((double)offset / kContraptionUnit), hi = (int)std::ceil((double)offset / kContraptionUnit);
    const float shift = (float)offset / kContraptionUnit * kCellSize;
    const Vector3 feet = own.toPlot(parent.toLocalOf(player.position, world.renderOrigin));
    for (const Int3& q : cells) {
        for (int k = lo; k <= hi; ++k) {
            const Int3 d = AxisStep(axis, k), c = { q.x + d.x, q.y + d.y, q.z + d.z };
            const int n = own.partAt(c);
            if (n >= 0 && !(n < (int)ignore.size() && ignore[n])) return true;
            if (own.micro.count(c)) return true;
        }
        const Vector3 min = Vector3Add({ q.x * kCellSize, q.y * kCellSize, q.z * kCellSize }, AxisVec(axis, shift));
        const Vector3 mid = Vector3Add(min, { 0.5f * kCellSize, 0.5f * kCellSize, 0.5f * kCellSize });
        if (CapsuleTouches(feet, min)) return true;
        // Terrain: the centre and the leading face. Corners would hold every body that rests on the ground.
        if (Solid(parent, own.toBody(mid)) || Solid(parent, own.toBody(Vector3Add(mid, AxisVec(axis, sign * 0.24f))))) return true;
        // Other plots and bodies sit in their own frames: the centre and eight inset corners.
        for (int s = 0; s < 9; ++s) {
            const float in = 0.2f;
            const Vector3 pt = s == 8 ? mid : Vector3Add(mid, { (s & 1) ? in : -in, (s & 2) ? in : -in, (s & 4) ? in : -in });
            const Vector3 local = own.toBody(pt);
            if (parent.plots) for (const auto& other : parent.plots->plots)
                if (other.get() != &own && other->partAt(other->cellAt(other->toPlot(local))) >= 0) return true;
            for (const Contraption& o : gContraptions) {
                if (o.state == kContraptionIdle || o.netId != parent.netId || o.vehicleNetId == self) continue;
                const Planetoid* v = Planetoid::findNet(o.vehicleNetId);
                if (!v || !v->plots || v->plots->plots.empty()) continue;
                const Plot& vp = *v->plots->plots[0];
                if (vp.partAt(vp.cellAt(vp.toPlot(v->toLocalD(parent.toWorldD(DVec3(local)))))) >= 0) return true;
            }
        }
    }
    return false;
}

// Plot axes to Euler angles (as the rocket's vehicle pose).
Vector3 EulerFromBasis(Vector3 ex, Vector3 ey, Vector3 ez) {
    const float r00 = ex.x, r01 = ey.x, r02 = ez.x, r12 = ez.y, r22 = ez.z;
    const float ay = -asinf(std::clamp(r02, -1.0f, 1.0f));
    const float az = atan2f(r01, r00), ax = atan2f(r12, r22);
    return { -ax * RAD2DEG, -ay * RAD2DEG, -az * RAD2DEG };
}

// The units a moving body stands from where it was lifted (signed, along the axis).
int Offset(const Contraption& c, int progress) {
    return (progress - (c.state == kContraptionExtending ? 0 : kPistonStroke)) * c.dir;
}

// The carrying body's pose: parent x plot frame, moved along the axis. Its local axes are east x, up y, north -z.
void Pose(const Scene& world, const Contraption& c, const Planetoid& parent, const Plot& own, Planetoid& v) {
    const double d = (double)Offset(c, c.progress) / kContraptionUnit * kCellSize;
    const Vector3 along = c.axis == 0 ? own.east : (c.axis == 1 ? own.up : own.north);
    v.worldPos = parent.toWorldD(own.origin + DVec3(along) * d);
    v.position = (v.worldPos - world.renderOrigin).toFloat();
    v.rotation = EulerFromBasis(parent.dirToWorld(own.east), parent.dirToWorld(own.up), Vector3Negate(parent.dirToWorld(own.north)));
    v.linearVelocity = parent.surfaceVelocity(v.position);
}

void SetMovingAxes(Plot& p) {
    p.origin = DVec3(0, 0, 0);
    p.east = { 1, 0, 0 };
    p.up = { 0, 1, 0 };
    p.north = { 0, 0, -1 };
}

std::unique_ptr<Planetoid> MakeBody(std::unique_ptr<PlotSet> plots, uint64_t netId) {
    float extent = 2.0f;
    for (const auto& kv : plots->plots[0]->cells)
        extent = std::max(extent, Vector3Length({ (kv.first.x + 0.5f) * kCellSize, (kv.first.y + 0.5f) * kCellSize, (kv.first.z + 0.5f) * kCellSize }) + 1.0f);
    auto v = std::make_unique<Planetoid>("contraption", DVec3(0, 0, 0), std::make_shared<EmptyField>(extent), extent);
    v->netId = netId;
    v->contraption = true;
    v->plots = std::move(plots);
    return v;
}

Planetoid* BodyOf(Scene& world, uint64_t netId) {
    for (auto& obj : world.objects)
        if (auto* p = dynamic_cast<Planetoid*>(obj.get()); p && p->netId == netId) return p;
    return nullptr;
}

void Tell(Contraption& c, const char* why) {
    if (c.said != why && why && gContraptionNotice) gContraptionNotice(why);
    c.said = why;
}

// Idle and powered (retracted) or unpowered (extended): take the body off the plot, unless its first step is blocked.
void TryLift(Scene& world, Contraption& c, Planetoid& parent, Plot& own, int state) {
    if (gNetRole != NetRole::Offline) return; // slice (c): a dedicated server is a Host
    const char* why = nullptr;
    std::vector<int> parts;
    if (!Contraption_BodyParts(own, c.netId, c.anchor, c.progress, parts, &why)) { Tell(c, why); return; }
    std::vector<char> ignore(own.parts.size(), 0);
    for (int i : parts) ignore[i] = 1;
    c.state = state;
    const int next = state == kContraptionExtending ? std::min(kPistonStroke, c.progress + kPistonStep) : std::max(0, c.progress - 2 * kPistonStep);
    const int sign = state == kContraptionExtending ? c.dir : -c.dir;
    if (Blocked(world, parent, own, CellsOf(own, parts), ignore, 0, c.axis, Offset(c, next), sign)) { c.state = kContraptionIdle; Tell(c, "Something is in the way"); return; }

    auto moving = std::make_unique<Plot>();
    SetMovingAxes(*moving);
    moving->founded = own.founded; // (#5422) the same base
    for (int i : parts) { // indices kept: machine contents, wear and furniture follow by index
        moving->putAt(i, own.parts[i]);
        if (auto it = own.damage.find(i); it != own.damage.end()) moving->damage[i] = it->second;
        if (auto it = own.freeX.find(i); it != own.freeX.end()) moving->freeX[i] = it->second;
    }
    for (int i : parts) own.remove(i);
    auto plots = std::make_unique<PlotSet>();
    const uint32_t movingId = plots->adopt(std::move(moving))->id;
    auto v = MakeBody(std::move(plots), NetId_Allocate(NetKind::Vehicle));
    v->parent = &world.rootObject;
    Factory::MoveMachines(parent.id, own.id, v->id, movingId, parts);
    c.parts = std::move(parts);
    c.vehicleNetId = v->netId;
    c.said = nullptr;
    Pose(world, c, parent, own, *v);
    world.objects.push_back(std::move(v));
}

// Put the parts back where the body stands now. False (stay lifted, retry) when there is no room. `putBack`: at the lift
// pose while hosting, where only a part in the way counts (the cells were the body's own).
bool TryLand(Scene& world, Contraption& c, Planetoid& parent, Plot& own, Planetoid& v, bool putBack = false) {
    Plot& moving = *v.plots->plots[0];
    const Int3 by = AxisStep(c.axis, Offset(c, c.progress) / kContraptionUnit);
    auto shifted = [&](int i) { Part p = moving.parts[i]; p.origin = { p.origin.x + by.x, p.origin.y + by.y, p.origin.z + by.z }; return p; };
    for (int i : c.parts) {
        if (i >= (int)own.parts.size() || own.parts[i].type != PartType::Count || !own.canPlace(shifted(i))) return false;
    }
    if (!putBack && Blocked(world, parent, own, CellsOf(moving, c.parts), {}, v.netId, c.axis, Offset(c, c.progress), c.dir)) return false;
    const bool append = gContraptionWatched && gContraptionWatched(); // (#5426) new indices: the clients' copies append
    std::vector<int> at;
    for (int i : c.parts) {
        int to = i;
        if (append) to = own.place(shifted(i));
        else own.restore(i, shifted(i));
        at.push_back(to);
        if (auto it = moving.damage.find(i); it != moving.damage.end()) own.damage[to] = it->second;
        if (auto it = moving.freeX.find(i); it != moving.freeX.end()) own.freeX[to] = it->second;
    }
    Factory::MoveMachines(v.id, moving.id, parent.id, own.id, c.parts, at);
    if (append) gContraptionRestored(parent, own, at);
    Factory::DropPlot(v.id, moving.id);
    world.objects.erase(std::remove_if(world.objects.begin(), world.objects.end(), [&](const auto& o) { return o.get() == &v; }), world.objects.end());
    c.parts.clear();
    c.vehicleNetId = 0;
    c.state = kContraptionIdle;
    return true;
}

} // namespace

bool Contraption_BodyParts(const Plot& pl, uint64_t netId, int drive, int progress, std::vector<int>& out, const char** why) {
    out.clear();
    auto refuse = [&](const char* text) { if (why) *why = text; out.clear(); return false; };
    if (drive < 0 || drive >= (int)pl.parts.size() || pl.parts[drive].type != PartType::Piston) return refuse("No drive there");
    int axis = 1, dir = 1;
    PistonFacing(pl.parts[drive], axis, dir);
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(pl.parts[drive], fp);
    const Int3 at = fp[0].first, step = AxisStep(axis, dir * (1 + progress / kContraptionUnit));
    const int front = pl.partAt({ at.x + step.x, at.y + step.y, at.z + step.z });
    if (front < 0 || front == drive || !Conducts(pl.parts[front])) return refuse("Nothing to move");
    out = ConnectedParts(pl, front, { 0, 1, 2 }, drive);
    if ((int)out.size() > kContraptionMaxParts) return refuse("Too big to move (over 512 parts)");

    std::vector<Int3> formed;
    for (int controller : pl.formed)
        for (const MbCellResult& cell : Multiblock_CheckController(pl, controller).cells) formed.push_back({ cell.world.x, cell.world.y, cell.world.z });
    std::vector<char> in(pl.parts.size(), 0);
    for (int i : out) in[i] = 1;
    for (int i : out) {
        const Part& p = pl.parts[i];
        if (PartUnbreakable(p)) return refuse("Part of it cannot be moved at all");
        if (p.type == PartType::MbController || p.type == PartType::MbHatch) return refuse("A multiblock cannot be moved");
        if (const char* name = PartMachineName(p.type); name && Deposits_Drill(Deposits_All(), name)) return refuse("A drill cannot be moved");
        if (p.type == PartType::Piston && Contraption_Find(netId, pl.id, i)) return refuse("Another drive is in the load");
    }
    for (const Int3& c : CellsOf(pl, out)) {
        // Banners, beds and pads are flat or partial: the walk never enters them, so one touching the load is what counts.
        static const Int3 around[7] = { { 0, 0, 0 }, { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
        for (const Int3& d : around) {
            const int n = pl.partAt({ c.x + d.x, c.y + d.y, c.z + d.z });
            if (n < 0) continue;
            const PartType t = pl.parts[n].type;
            if (ClaimBannerTier(t) >= 0) return refuse("A claim banner stays where it is");
            if (t == PartType::Bed) return refuse("A bed stays where it is");
            if (t == PartType::LaunchPad) return refuse("A launch pad stays where it is");
        }
        if (std::find(formed.begin(), formed.end(), c) != formed.end()) return refuse("A multiblock cannot be moved");
        if (pl.micro.count(c)) return refuse("Microblocks cannot be moved yet");
    }
    if (!pl.belts.empty()) { // a run in a carried cell, or lying on one
        const std::vector<Int3> cells = CellsOf(pl, out);
        for (const ConduitRun& run : pl.belts)
            for (const CInt3& s : Conduit_Slots(run)) {
                const CInt3 q = Conduit_CellOf(s);
                for (const Int3& c : cells)
                    if (q.x == c.x && q.z == c.z && (q.y == c.y || q.y == c.y + 1)) return refuse("Belts and tubes cannot be moved yet");
            }
    }
    return true;
}

bool Contraption_Assemble(Plot& pl, uint64_t netId, int anchor, Contraption& out, const char** why) {
    out = Contraption();
    if (const Contraption* have = Contraption_Find(netId, pl.id, anchor)) { out = *have; return true; }
    std::vector<int> parts;
    if (!Contraption_BodyParts(pl, netId, anchor, 0, parts, why)) return false;
    out.plotId = pl.id;
    out.netId = netId;
    out.anchor = anchor;
    PistonFacing(pl.parts[anchor], out.axis, out.dir);
    Insert(out);
    return true;
}

bool Contraption_Disassemble(Plot& pl, Contraption& c) {
    (void)pl;
    for (size_t i = 0; i < gContraptions.size(); ++i)
        if (Key(gContraptions[i]) == Key(c) && gContraptions[i].state == kContraptionIdle && gContraptions[i].progress == 0) { gContraptions.erase(gContraptions.begin() + (ptrdiff_t)i); return true; }
    return false;
}

const Contraption* Contraption_Find(uint64_t netId, uint32_t plotId, int anchor) {
    for (const Contraption& c : gContraptions)
        if (c.netId == netId && c.plotId == plotId && c.anchor == anchor) return &c;
    return nullptr;
}

const std::vector<Contraption>& Contraption_All() { return gContraptions; }

void Contraption_Reset() {
    gContraptions.clear();
    gPendingBodies.clear();
}

void Contraption_PutBack(Scene& world) {
    if (gNetRole == NetRole::Offline) return;
    for (Contraption& c : gContraptions) {
        if (c.state == kContraptionIdle) continue;
        Planetoid* parent = BodyOf(world, c.netId);
        Plot* own = parent && parent->plots ? parent->plots->byId(c.plotId) : nullptr;
        Planetoid* v = own ? BodyOf(world, c.vehicleNetId) : nullptr;
        if (!v || !v->plots || v->plots->plots.empty()) continue;
        const int was = c.progress;
        c.progress = c.state == kContraptionExtending ? 0 : kPistonStroke;
        Pose(world, c, *parent, *own, *v);
        if (!TryLand(world, c, *parent, *own, *v, true)) { c.progress = was; Pose(world, c, *parent, *own, *v); }
    }
}

bool Contraption_ReleasePlot(uint64_t netId, uint32_t plotId) {
    for (const Contraption& c : gContraptions)
        if (c.netId == netId && c.plotId == plotId && (c.state != kContraptionIdle || c.progress != 0)) return false;
    for (size_t i = gContraptions.size(); i-- > 0;)
        if (gContraptions[i].netId == netId && gContraptions[i].plotId == plotId) gContraptions.erase(gContraptions.begin() + (ptrdiff_t)i);
    return true;
}

void Contraption_Pose(Scene& world) {
    for (const Contraption& c : gContraptions) {
        if (c.state == kContraptionIdle) continue;
        const Planetoid* parent = BodyOf(world, c.netId);
        const Plot* own = parent && parent->plots ? parent->plots->byId(c.plotId) : nullptr;
        Planetoid* v = own ? BodyOf(world, c.vehicleNetId) : nullptr;
        if (v) Pose(world, c, *parent, *own, *v);
    }
}

void Contraption_UpdateWorld(Scene& world) {
    Contraption_PutBack(world);
    for (size_t i = 0; i < gContraptions.size();) {
        Contraption& c = gContraptions[i];
        Planetoid* parent = BodyOf(world, c.netId);
        Plot* own = parent && parent->plots ? parent->plots->byId(c.plotId) : nullptr;
        if (!own) { ++i; continue; } // not loaded: hold
        const bool alive = c.anchor >= 0 && c.anchor < (int)own->parts.size() && own->parts[c.anchor].type == PartType::Piston;
        if (c.state == kContraptionIdle) {
            if (!alive) { gContraptions.erase(gContraptions.begin() + (ptrdiff_t)i); continue; }
            const bool powered = PistonPowered(*own, c.anchor);
            // A lift walks the whole load, so a refused or blocked one is not tried again every tick.
            const int go = powered && c.progress == 0 ? kContraptionExtending : (!powered && c.progress == kPistonStroke ? kContraptionRetracting : kContraptionIdle);
            if (go == kContraptionIdle) c.wait = 0;
            else if (c.wait > 0) --c.wait;
            else {
                TryLift(world, c, *parent, *own, go);
                if (c.state == kContraptionIdle) c.wait = kPistonRetryTicks - 1;
            }
        }
        if (c.state != kContraptionIdle && gNetRole == NetRole::Offline) {
            Planetoid* v = BodyOf(world, c.vehicleNetId);
            if (v && v->plots && !v->plots->plots.empty()) {
                const bool out = c.state == kContraptionExtending;
                const int target = out ? kPistonStroke : 0;
                if (c.progress != target) {
                    const int next = out ? std::min(target, c.progress + kPistonStep) : std::max(target, c.progress - 2 * kPistonStep);
                    const Plot& moving = *v->plots->plots[0];
                    if (!Blocked(world, *parent, *own, CellsOf(moving, c.parts), {}, v->netId, c.axis, Offset(c, next), out ? c.dir : -c.dir)) c.progress = next;
                }
                Pose(world, c, *parent, *own, *v);
                if (c.progress == target) TryLand(world, c, *parent, *own, *v);
            }
        }
        ++i;
    }
}

static void Contraption_SaveLine(FILE* f, const Contraption& c) {
    fprintf(f, "contraption %llu %u %d %d %d %.6f %d", (unsigned long long)c.netId, c.plotId, c.anchor, c.axis, c.dir, c.Extension(), (int)c.parts.size());
    for (int p : c.parts) fprintf(f, " %d", p);
    fprintf(f, " %d %d %d %llu\n", c.state, c.progress, c.team, (unsigned long long)c.vehicleNetId);
}

void Contraption_Save(FILE* f) {
    for (const Contraption& c : gContraptions) Contraption_SaveLine(f, c);
}

// (#3839 C1e) Plot ids are per-PlotSet counters: two bodies can share one id (a known C1 limit).
static bool BodyInSet(const PlotSet& set, const Contraption& c) {
    for (const auto& p : set.plots) if (p->id == c.plotId) return true;
    return false;
}
static bool OwnedBy(const PlotSet& set, const Contraption& c, uint64_t bodyNetId) { return bodyNetId != 0 ? c.netId == bodyNetId : BodyInSet(set, c); }
int Contraption_CountFor(const PlotSet& set, uint64_t bodyNetId) {
    int n = 0;
    for (const Contraption& c : gContraptions) if (OwnedBy(set, c, bodyNetId)) ++n;
    return n;
}
void Contraption_SaveFor(const PlotSet& set, FILE* f, uint64_t bodyNetId) {
    for (const Contraption& c : gContraptions) if (OwnedBy(set, c, bodyNetId)) Contraption_SaveLine(f, c);
}

bool Contraption_LoadLine(const std::string& line) {
    // Parse one "contraption ..." line. A line from before slice (a) has no tail: its parts never left the grid, so it
    // loads as an idle, retracted drive. False for any other or malformed line.
    std::istringstream is(line);
    std::string tag;
    if (!(is >> tag) || tag != "contraption") return false;
    Contraption c;
    unsigned pid = 0;
    unsigned long long nid = 0, vid = 0;
    double extension = 0.0;
    int n = 0;
    if (!(is >> nid >> pid >> c.anchor >> c.axis >> c.dir >> extension >> n)) return false;
    if (n < 0 || n > 4096) return false;
    if (c.dir != 1 && c.dir != -1) return false; // an old-format line must not parse
    if (c.axis < 0 || c.axis > 2) return false;
    c.netId = nid;
    c.plotId = pid;
    c.parts.assign((size_t)n, 0);
    for (int i = 0; i < n; ++i) if (!(is >> c.parts[(size_t)i]) || c.parts[(size_t)i] < 0) return false;
    if (is >> c.state >> c.progress >> c.team >> vid) {
        if (c.state < kContraptionIdle || c.state > kContraptionRetracting) return false;
        c.progress = std::clamp(c.progress, 0, kPistonStroke);
        c.vehicleNetId = vid;
    } else c.state = kContraptionIdle, c.progress = 0;
    if (c.state == kContraptionIdle) c.parts.clear();
    Insert(c);
    return true;
}

void Contraption_SaveBodies(FILE* f) {
    for (const Contraption& c : gContraptions) {
        if (c.state == kContraptionIdle) continue;
        const Planetoid* v = Planetoid::findNet(c.vehicleNetId);
        if (!v || !v->plots) continue;
        fprintf(f, "contraption_body %llu %u %d %llu\n", (unsigned long long)c.netId, c.plotId, c.anchor, (unsigned long long)c.vehicleNetId);
        v->plots->save(f, v->netId);
        Factory::Save(f, v->id);
    }
}

bool Contraption_LoadBodyLine(const char* tok, FILE* f) {
    if (std::string(tok) != "contraption_body") return false;
    unsigned long long src = 0, vid = 0;
    unsigned plot = 0;
    int drive = 0;
    if (fscanf(f, " %llu %u %d %llu", &src, &plot, &drive, &vid) != 4) return true;
    auto plots = std::make_unique<PlotSet>();
    if (!plots->load(f) || plots->plots.empty()) return true;
    const std::vector<std::string> machines = Factory::ReadSaved(f);
    SetMovingAxes(*plots->plots[0]);
    auto v = MakeBody(std::move(plots), vid);
    NetId_Note(vid);
    Factory::LoadSaved(v->id, machines);
    gPendingBodies.push_back(std::move(v));
    return true;
}

void Contraption_LoadDone(Scene& world) {
    // A damaged save: a moving record keeps only the indices its body really holds; with none (or no body) it is idle
    // again, and a body no record names is dropped.
    for (Contraption& c : gContraptions) {
        if (c.state == kContraptionIdle) continue;
        const Plot* moving = nullptr;
        for (const auto& v : gPendingBodies)
            if (v->netId == c.vehicleNetId) moving = v->plots->plots[0].get();
        std::sort(c.parts.begin(), c.parts.end());
        c.parts.erase(std::unique(c.parts.begin(), c.parts.end()), c.parts.end());
        c.parts.erase(std::remove_if(c.parts.begin(), c.parts.end(), [&](int i) {
            return !moving || i >= (int)moving->parts.size() || moving->parts[i].type == PartType::Count;
        }), c.parts.end());
        if (c.parts.empty()) c.state = kContraptionIdle, c.progress = 0, c.vehicleNetId = 0;
    }
    for (auto& v : gPendingBodies) {
        if (std::none_of(gContraptions.begin(), gContraptions.end(), [&](const Contraption& c) { return c.vehicleNetId == v->netId; })) continue;
        v->parent = &world.rootObject;
        world.objects.push_back(std::move(v));
    }
    gPendingBodies.clear();
    Contraption_Pose(world);
    Contraption_PutBack(world); // a load into a hosted game
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <chrono>
#include <string>
#include "rotationplot.h"
#include "unit_helpers.h"
#include "world.h"

namespace {
constexpr uint64_t kBody = 900;

// A body with one plot: a piston facing +x (part 0), a cube in front (part 1) and a shaft that powers it (part 2). The
// plot stands `height` m over the ground at the pole; `down` turns its x axis into the ground.
struct Rig {
    Scene& world = UnitTest::FieldOnlyScene();
    Planetoid* body = nullptr;
    Plot* plot = nullptr;
    DVec3 playerWas = player.position;

    explicit Rig(float height = 60.0f, bool down = false) {
        Contraption_Reset();
        world.objects.clear();
        auto* b = new Planetoid("unit", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 100.0f);
        auto field = std::make_shared<PlanetField>(7u, 100.0f, false);
        b->field = field;
        float ground = field->radius + field->elevation({ 0, 1, 0 }) + 20.0f; // then down to the surface as densityAt has it
        while (ground > 0.0f && b->densityAt({ 0.0f, ground, 0.0f }) < ISO_LEVEL) ground -= 0.05f;
        b->netId = kBody;
        b->plots = std::make_unique<PlotSet>();
        plot = b->plots->createAt(7u, { 0.0f, ground + height, 0.0f });
        plot->up = down ? Vector3{ 1, 0, 0 } : Vector3{ 0, 1, 0 };
        plot->east = down ? Vector3{ 0, -1, 0 } : Vector3{ 1, 0, 0 };
        plot->north = { 0, 0, 1 };
        world.objects.push_back(std::unique_ptr<Object>(b));
        body = b;
        plot->place({ PartType::Piston, { 0, 0, 0 }, (uint8_t)RotationPlot_OrientFor({ 1, 0, 0 }), 0 });
        plot->place({ PartType::Cube, { 1, 0, 0 }, 0, 1, 3 });
        plot->place({ PartType::Shaft, { 0, 1, 0 }, 0, 0 });
        player.position = DVec3(0.0, -5000.0, 0.0);
    }
    ~Rig() {
        player.position = playerWas;
        Contraption_Reset();
        world.objects.clear();
    }
    bool assemble(const char** why = nullptr) { Contraption c; return Contraption_Assemble(*plot, kBody, 0, c, why); }
    void run(int ticks) { for (int i = 0; i < ticks; ++i) Contraption_UpdateWorld(world); }
    const Contraption& record() { return Contraption_All().at(0); }
    bool cubeAt(int x) const { return plot->partAt({ x, 0, 0 }) == 1; }
};

std::string Describe(Rig& r) {
    std::string s;
    for (const Contraption& c : Contraption_All())
        s += std::to_string(c.state) + " " + std::to_string(c.progress) + " " + std::to_string(c.parts.size()) + ";";
    for (const auto& pl : r.body->plots->plots)
        for (const Part& p : pl->parts) s += std::to_string((int)p.type) + "@" + std::to_string(p.origin.x) + "," + std::to_string(p.origin.y) + " ";
    return s;
}
} // namespace

TEST(Contraption, ConnectedPartsWalksFacesStopsAndDeadAnchors) {
    Plot pl;
    pl.place({ PartType::Cube, { 0, 0, 0 }, 0, 0 });
    pl.place({ PartType::Cube, { 1, 0, 0 }, 0, 0 });
    pl.place({ PartType::Cube, { 0, 1, 0 }, 0, 0 });
    pl.place({ PartType::Shaft, { -1, 0, 0 }, 0, 0 });
    pl.place({ PartType::Cube, { -2, 0, 0 }, 0, 0 });
    EXPECT_EQ(ConnectedParts(pl, 0, { 0, 1, 2 }), (std::vector<int>{ 0, 1, 2 })) << "the shaft stops the walk";
    EXPECT_EQ(ConnectedParts(pl, 0, { 0 }), (std::vector<int>{ 0, 1 }));
    EXPECT_EQ(ConnectedParts(pl, 0, { 0, 1, 2 }, 1), (std::vector<int>{ 0, 2 })) << "never through part 1";
    pl.remove(0);
    EXPECT_TRUE(ConnectedParts(pl, 0, { 0 }).empty());
}

TEST(Contraption, BodyWalkStartsInFrontAndNeverPassesTheDrive) {
    Rig r;
    r.plot->place({ PartType::Cube, { -1, 0, 0 }, 0, 0 }); // 3: the base behind the drive
    r.plot->place({ PartType::Cube, { 2, 0, 0 }, 0, 0 });  // 4
    r.plot->place({ PartType::Cube, { 2, 0, 1 }, 0, 0 });  // 5
    std::vector<int> parts;
    ASSERT_TRUE(Contraption_BodyParts(*r.plot, kBody, 0, 0, parts));
    EXPECT_EQ(parts, (std::vector<int>{ 1, 4, 5 }));
    EXPECT_FALSE(Contraption_BodyParts(*r.plot, kBody, 0, kPistonStroke, parts)) << "nothing two cells further out";
}

TEST(Contraption, RefusesWhatMustNotMove) {
    auto refused = [](auto build) {
        Rig r;
        build(*r.plot);
        const char* why = nullptr;
        const bool ok = r.assemble(&why);
        return !ok && why && Contraption_All().empty();
    };
    auto add = [](PartType t) { return [t](Plot& p) { ASSERT_GE(p.place({ t, { 2, 0, 0 }, 0, 0 }), 0); }; };
    EXPECT_FALSE(refused([](Plot&) {})) << "the plain rig assembles";
    EXPECT_TRUE(refused([](Plot& p) { p.remove(1); })) << "empty";
    EXPECT_TRUE(refused(add(PartType::ClaimBanner)));
    EXPECT_TRUE(refused(add(PartType::Bed)));
    EXPECT_TRUE(refused(add(PartType::LaunchPad)));
    EXPECT_TRUE(refused(add(PartType::RuinCache))) << "unbreakable";
    EXPECT_TRUE(refused(add(PartType::MbController)));
    EXPECT_TRUE(refused(add(PartType::Miner))) << "a drill";
    EXPECT_TRUE(refused([](Plot& p) { p.micro[{ 1, 0, 0 }]; })) << "microblocks";
    EXPECT_TRUE(refused([](Plot& p) {
        ConduitRun run; run.kind = ConduitKind::Belt; run.material = "basic"; run.size = kBeltWidth; run.points = { { 8, 8, 4 }, { 16, 8, 4 } };
        ASSERT_NE(p.addRun(run), 0);
    })) << "a belt lying on a carried part";
    EXPECT_TRUE(refused([](Plot& p) {
        for (int x = 2; x < 26; ++x) for (int z = 0; z < 24; ++z) ASSERT_GE(p.place({ PartType::Cube, { x, 0, z }, 0, 0 }), 0);
    })) << "over the cap";
}

TEST(Contraption, LiftMovesTwoCellsAndLandsUnderTheSameIndicesThenReturns) {
    Rig r;
    r.plot->damage[1] = 0.25f;
    r.plot->freeX[1] = FreeXform{ 3, 4, 900 };
    ASSERT_TRUE(r.assemble());
    r.run(1);
    EXPECT_EQ(r.record().state, kContraptionExtending);
    EXPECT_EQ(r.plot->parts[1].type, PartType::Count) << "lifted: the slot stays, dead";
    ASSERT_EQ(r.world.objects.size(), 2u);
    Contraption c = r.record();
    EXPECT_FALSE(Contraption_Disassemble(*r.plot, c)) << "a moving drive is not released";
    r.run(200);
    EXPECT_EQ(r.record().state, kContraptionIdle);
    EXPECT_EQ(r.record().progress, kPistonStroke);
    EXPECT_EQ(r.world.objects.size(), 1u) << "the moving body is gone";
    ASSERT_TRUE(r.cubeAt(3));
    EXPECT_EQ(r.plot->parts[1].material, 1);
    EXPECT_EQ(r.plot->parts[1].tint, 3);
    EXPECT_FLOAT_EQ(r.plot->damage.at(1), 0.25f);
    EXPECT_EQ(r.plot->freeX.at(1).yaw10, 900);
    r.plot->remove(2); // power off: it goes back
    r.run(100);
    EXPECT_EQ(r.record().progress, 0);
    EXPECT_TRUE(r.cubeAt(1));
    EXPECT_FLOAT_EQ(r.plot->damage.at(1), 0.25f);
}

TEST(Contraption, StopsAtAPartAndGoesOnWhenItIsGone) {
    Rig r;
    ASSERT_TRUE(r.assemble());
    r.run(1);
    const int wall = r.plot->place({ PartType::Cube, { 3, 0, 0 }, 0, 0 });
    r.run(300);
    EXPECT_EQ(r.record().state, kContraptionExtending) << "held, not pushed, not dropped";
    EXPECT_LE(r.record().progress, kContraptionUnit) << "no further than the cell before the wall";
    r.plot->remove(wall);
    r.run(200);
    EXPECT_TRUE(r.cubeAt(3));
}

TEST(Contraption, ABlockedLiftIsTriedAgainOnlyEveryRetryTicks) {
    Rig r;
    r.plot->place({ PartType::Shaft, { 2, 0, 0 }, 0, 0 }); // 3: in the way of the first step
    ASSERT_TRUE(r.assemble());
    r.run(1);
    ASSERT_EQ(r.record().state, kContraptionIdle);
    r.plot->remove(3);
    r.run(kPistonRetryTicks - 1);
    EXPECT_EQ(r.record().state, kContraptionIdle) << "still waiting";
    r.run(1);
    EXPECT_EQ(r.record().state, kContraptionExtending);
}

TEST(Contraption, StopsAtTerrain) {
    Rig r(1.6f, true);
    ASSERT_TRUE(r.assemble());
    r.run(300);
    EXPECT_EQ(r.record().state, kContraptionExtending);
    EXPECT_GT(r.record().progress, 0);
    EXPECT_LT(r.record().progress, kPistonStroke);
}

TEST(Contraption, StopsAtThePlayer) {
    Rig r;
    ASSERT_TRUE(r.assemble());
    player.position = r.body->toWorldD(DVec3(r.plot->toBody({ 2.4f, -0.5f, 0.25f })));
    r.run(300);
    EXPECT_EQ(r.record().state, kContraptionExtending);
    EXPECT_LT(r.record().progress, kPistonStroke);
    player.position = DVec3(0.0, -5000.0, 0.0);
    r.run(200);
    EXPECT_TRUE(r.cubeAt(3));
}

TEST(Contraption, SavedMidMoveLoadsAndFinishes) {
    Rig r;
    ASSERT_TRUE(r.assemble());
    r.run(30);
    const int progress = r.record().progress;
    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    Contraption_SaveBodies(f);
    r.body->plots->save(f, kBody);
    fflush(f);
    rewind(f);
    Contraption_Reset();
    EXPECT_TRUE(Contraption_All().empty());
    r.world.objects.resize(1); // the old moving body goes with its world
    char tok[64] = {};
    ASSERT_EQ(fscanf(f, " %63s", tok), 1);
    ASSERT_TRUE(Contraption_LoadBodyLine(tok, f));
    auto plots = std::make_unique<PlotSet>();
    ASSERT_TRUE(plots->load(f));
    fclose(f);
    r.body->plots = std::move(plots);
    r.plot = r.body->plots->byId(7u);
    ASSERT_NE(r.plot, nullptr);
    r.plot->up = { 0, 1, 0 }; r.plot->east = { 1, 0, 0 }; r.plot->north = { 0, 0, 1 };
    Contraption_LoadDone(r.world);
    ASSERT_EQ(r.world.objects.size(), 2u);
    ASSERT_EQ(Contraption_All().size(), 1u);
    EXPECT_EQ(r.record().progress, progress);
    EXPECT_EQ(r.record().state, kContraptionExtending);
    r.run(200);
    EXPECT_TRUE(r.cubeAt(3));
    EXPECT_EQ(r.world.objects.size(), 1u);
}

TEST(Contraption, HostingPutsALiftedBodyBackWithoutMovingIt) {
    const NetRole was = gNetRole;
    for (const bool retracting : { false, true }) {
        Rig r;
        ASSERT_TRUE(r.assemble());
        if (retracting) {
            r.run(200);
            ASSERT_TRUE(r.cubeAt(3));
            r.plot->remove(2); // power off
        }
        r.run(20);
        ASSERT_NE(r.record().state, kContraptionIdle);
        gNetRole = NetRole::Host;
        Contraption_PutBack(r.world);
        EXPECT_EQ(r.record().state, kContraptionIdle);
        EXPECT_EQ(r.record().progress, retracting ? kPistonStroke : 0);
        EXPECT_TRUE(r.cubeAt(retracting ? 3 : 1)) << "where it was lifted";
        EXPECT_EQ(r.world.objects.size(), 1u);
        r.run(100);
        EXPECT_EQ(r.record().state, kContraptionIdle) << "and it is not lifted again";
        gNetRole = was;
    }
}

TEST(Contraption, DISABLED_BlockedLiftCost) { // 512 parts; run by hand with an -O3 build
    for (const int bz : { 0, 7 }) {
        Rig r;
        r.plot->remove(1);
        for (int x = 1; x <= 8; ++x) for (int y = 0; y < 8; ++y) for (int z = 0; z < 8; ++z) ASSERT_GE(r.plot->place({ PartType::Cube, { x, y, z }, 0, 0 }), 0);
        ASSERT_GE(r.plot->place({ PartType::Shaft, { 9, bz, bz }, 0, 0 }), 0);
        ASSERT_TRUE(r.assemble());
        const int n = 600;
        double best = 1e9;
        for (int rep = 0; rep < 3; ++rep) {
            const double t0 = std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
            r.run(n);
            best = std::min(best, (std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count() - t0) * 1000.0 / n);
        }
        ASSERT_EQ(r.record().state, kContraptionIdle);
        printf("TIMING blocker %d: %.4f ms per tick, %.4f ms per attempt\n", bz, best, best * kPistonRetryTicks);
    }
}

TEST(Contraption, APlotWithALiftedLoadCannotLeave) {
    Rig r;
    ASSERT_TRUE(r.assemble());
    r.run(1);
    EXPECT_FALSE(Contraption_ReleasePlot(kBody, 7u));
    EXPECT_EQ(Contraption_All().size(), 1u);
    r.run(200);
    EXPECT_TRUE(Contraption_ReleasePlot(kBody, 8u)) << "another plot";
    EXPECT_FALSE(Contraption_ReleasePlot(kBody, 7u)) << "extended: the load would be stranded";
    Contraption c = r.record();
    EXPECT_FALSE(Contraption_Disassemble(*r.plot, c)) << "nor is the drive released";
    r.plot->remove(2); // power off: it comes back
    r.run(100);
    EXPECT_EQ(Contraption_All().size(), 1u);
    EXPECT_TRUE(Contraption_ReleasePlot(kBody, 7u));
    EXPECT_TRUE(Contraption_All().empty()) << "the idle drive is dropped with its plot";
}

TEST(Contraption, ALiftedBodyIsPosedOnASpinningParentBeforeTheStep) {
    Rig r;
    ASSERT_TRUE(r.assemble());
    r.body->spin = { 30.0f, 0.0f, 0.0f }; // about x: the plot stands at the y pole
    r.run(30);
    const Planetoid* v = Planetoid::findNet(r.record().vehicleNetId);
    ASSERT_NE(v, nullptr);
    const DVec3 local = r.plot->origin + DVec3(r.plot->east) * ((double)r.record().progress / kContraptionUnit * kCellSize);
    const DVec3 was = v->worldPos;
    advanceBodies(r.world, 1.0f);
    Contraption_Pose(r.world); // what main.cpp does before the player and the drives step
    EXPECT_LT((v->worldPos - r.body->toWorldD(local)).length(), 1e-3);
    EXPECT_GT((v->worldPos - was).length(), 1.0) << "the parent did turn";
}

TEST(Contraption, ADamagedSaveDropsBadIndicesAndIdlesARecordWithNoBody) {
    Rig r;
    ASSERT_TRUE(r.assemble());
    r.run(30);
    const uint64_t vid = r.record().vehicleNetId;
    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    Contraption_SaveBodies(f);
    fflush(f);
    rewind(f);
    for (const bool body : { true, false }) {
        Contraption_Reset();
        r.world.objects.resize(1);
        if (body) {
            char tok[64] = {};
            ASSERT_EQ(fscanf(f, " %63s", tok), 1);
            ASSERT_TRUE(Contraption_LoadBodyLine(tok, f));
        }
        // parts: a dead slot (0), the cube (1), the cube again and one past the end
        ASSERT_TRUE(Contraption_LoadLine("contraption 900 7 0 0 1 0.1 4 0 1 1 99 1 200 0 " + std::to_string(vid)));
        Contraption_LoadDone(r.world);
        if (body) {
            EXPECT_EQ(r.record().parts, (std::vector<int>{ 1 }));
            r.run(300);
            EXPECT_TRUE(r.cubeAt(3));
        } else {
            EXPECT_EQ(r.record().state, kContraptionIdle);
            EXPECT_TRUE(r.record().parts.empty());
            EXPECT_EQ(r.record().vehicleNetId, 0u);
        }
    }
    fclose(f);
}

TEST(Contraption, TwoRunsMatchTickForTick) {
    auto run = [] {
        Rig r;
        EXPECT_TRUE(r.assemble());
        std::string s;
        for (int i = 0; i < 160; ++i) { r.run(1); if (i == 140) r.plot->remove(2); s += Describe(r) + "\n"; }
        return s;
    };
    EXPECT_EQ(run(), run());
}

TEST(Contraption, LoadLineRejectsGarbageAndReadsALineWithoutATail) {
    Contraption_Reset();
    EXPECT_FALSE(Contraption_LoadLine("contraption 7 0 0 1"));
    EXPECT_FALSE(Contraption_LoadLine("plot 42"));
    EXPECT_FALSE(Contraption_LoadLine(""));
    EXPECT_TRUE(Contraption_LoadLine("contraption 0 42 0 2 1 0.500000 2 0 1"));
    ASSERT_EQ(Contraption_All().size(), 1u);
    EXPECT_EQ(Contraption_All()[0].state, kContraptionIdle);
    EXPECT_EQ(Contraption_All()[0].progress, 0);
    EXPECT_TRUE(Contraption_All()[0].parts.empty()) << "they never left the grid";
    Contraption_Reset();
}

TEST(PlotSetSave, ContraptionSectionFiltersByBodyNetId) {
    Contraption_Reset();
    // Two bodies' plot sets with the same plot id 9: each save carries only its own body's drive.
    PlotSet sets[2];
    const uint64_t ids[2] = { 501, 502 };
    for (int i = 0; i < 2; ++i) {
        auto pl = std::make_unique<Plot>();
        pl->id = 9;
        EXPECT_EQ(pl->place({ PartType::Piston, { 0, 0, 0 }, 0, 0 }), 0);
        EXPECT_EQ(pl->place({ PartType::Cube, { 0, 0, 1 }, 0, 0 }), 1);
        Contraption c;
        EXPECT_TRUE(Contraption_Assemble(*pl, ids[i], 0, c));
        sets[i].plots.push_back(std::move(pl));
    }
    ASSERT_EQ(Contraption_All().size(), 2u);
    for (int i = 0; i < 2; ++i) {
        FILE* f = UnitTest::ScratchFile();
        ASSERT_NE(f, nullptr);
        sets[i].save(f, ids[i]);
        fflush(f);
        rewind(f);
        std::string text;
        char buf[256];
        while (fgets(buf, sizeof buf, f)) text += buf;
        fclose(f);
        EXPECT_NE(text.find("contraptions 1\n"), std::string::npos) << text;
        EXPECT_NE(text.find("contraption " + std::to_string(ids[i]) + " 9 "), std::string::npos) << text;
        EXPECT_EQ(text.find("contraption " + std::to_string(ids[1 - i]) + " 9 "), std::string::npos) << text;
    }
    Contraption_Reset();
}
#endif
