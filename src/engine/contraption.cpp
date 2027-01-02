// (#3839) Contraption core: what a drive lifts, the move itself (piston, bearing or gantry), and its save records.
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
#include "rotationplot.h"
#include "scene.h"
#include "simclock.h"
#include "terraintool.h"
#include "trees.h"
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

// (#3839 C1d) A drive's facing: its local +z through Orientation(p.orient) (row-major, v'=M v),
// the image of +z being column 2. Writes the plot axis (0/1/2) and its sign (+1/-1).
void DriveFacing(const Part& p, int& axis, int& dir) {
    const int* M = Orientation(p.orient);
    const int v[3] = { M[2], M[5], M[8] };
    int found = -1, sign = 1, nz = 0;
    for (int i = 0; i < 3; ++i) if (v[i]) { ++nz; found = i; sign = v[i] > 0 ? 1 : -1; }
    if (nz == 1) { axis = found; dir = sign; } else { axis = 1; dir = 1; }
}

// (#3839) A drive's shaft speed now, capped at the drive's limit. False while unknown.
bool DriveSpeed(const Planetoid& parent, const Plot& own, int drive, int& milli) {
    milli = 0;
    if (gContraptionSpeed) {
        if (!gContraptionSpeed(parent.netId, own.id, drive, milli)) return false;
    } else {
        const RotationView v = Factory::RotationAt(parent.id, own.id, drive);
        if (!v.valid) return false;
        milli = (int)std::lround(v.rpm * 1000.0f);
    }
    milli = std::clamp(milli, -kContraptionMaxRpm * 1000, kContraptionMaxRpm * 1000);
    return true;
}

// (#3839 d) The same for a gantry's rail, capped at the piston's limit: positive carries along the plot axis, whichever way
// each segment faces (segments of one rail may face either way).
bool RailSpeed(const Planetoid& parent, const Plot& own, int rail, int& milli) {
    if (!DriveSpeed(parent, own, rail, milli)) return false;
    milli = std::clamp(milli, -kPistonMaxMilli, kPistonMaxMilli);
    return true;
}

// (#5665) The same for a piston: positive extends, which is a positive turn about the drive's own shaft axis (local +x).
bool PistonSpeed(const Planetoid& parent, const Plot& own, int drive, int& milli) {
    if (!RailSpeed(parent, own, drive, milli)) return false;
    RotationPartMsg m;
    if (RotationPlot_Describe(own.parts[drive], drive, m)) milli *= m.axisSign;
    return true;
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

// (slice c) The players' feet in `own`'s plot space.
std::vector<Vector3> FeetIn(Scene& world, const Planetoid& parent, const Plot& own) {
    if (!gContraptionPlayers) return { own.toPlot(parent.toLocalOf(player.position, world.renderOrigin)) };
    std::vector<Vector3> out = gContraptionPlayers(parent.netId);
    for (Vector3& p : out) p = own.toPlot(p);
    return out;
}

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

// (#3839) Is the plot point `pt` (metres, in `own`) inside a part of another plot of `parent`, or of another moving body?
bool OtherTaken(const Planetoid& parent, const Plot& own, Vector3 pt, uint64_t self) {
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
    return false;
}

// (#3839 b) `v` turned `angle` radians about plot axis 0/1/2; a positive quarter is RotateOrientation's.
Vector3 Turn(Vector3 v, int axis, float angle) {
    const float c = cosf(angle), s = sinf(angle);
    if (axis == 0) return { v.x, v.y * c - v.z * s, v.y * s + v.z * c };
    if (axis == 1) return { v.x * c + v.z * s, v.y, -v.x * s + v.z * c };
    return { v.x * c - v.y * s, v.x * s + v.y * c, v.z };
}

// The same in whole quarter turns, on cell offsets.
Int3 TurnCell(Int3 d, int axis, int quarters) {
    for (int i = 0; i < quarters; ++i) d = axis == 0 ? Int3{ d.x, -d.z, d.y } : (axis == 1 ? Int3{ d.z, d.y, -d.x } : Int3{ -d.y, d.x, d.z });
    return d;
}

// A bearing's angle in plot coordinates. The plot frame is left-handed, so a positive shaft speed (signed in the body, as the
// shaft models draw it) is a negative turn here.
float Angle(int progress) { return -(float)((double)progress / kQuarterTurn * (PI / 2.0)); }

// The one cell of the drive (also after it is gone: a removed part keeps its origin and orient).
Int3 DriveCell(const Plot& own, int drive) {
    const int* M = Orientation(own.parts[drive].orient);
    auto off = [&](int row) { return (M[row] + M[row + 1] + M[row + 2]) < 0 ? -1 : 0; };
    const Int3 o = own.parts[drive].origin;
    return { o.x + off(0), o.y + off(3), o.z + off(6) };
}

// A loaded record can name an index the plot does not have.
bool HasDriveSlot(const Plot& own, int drive) { return drive >= 0 && drive < (int)own.parts.size(); }

int FloorCell(int units) { return units >= 0 ? units / kContraptionUnit : -((-units + kContraptionUnit - 1) / kContraptionUnit); }

bool IsCarriage(const Plot& at, int i) { return HasDriveSlot(at, i) && at.parts[i].type == PartType::GantryCarriage; }

// (#3839 d) The gantry shaft of `own` behind the carriage `carriage` of `at` (the plot before the lift, the moving plot after:
// both hold it on the cell it started from), `k` cells along `axis`. Its part index, or -1. `axis` -1: any axis the carriage
// can ride (not its facing), written back.
int RailUnder(const Plot& own, const Plot& at, int carriage, int& axis, int k) {
    if (!IsCarriage(at, carriage)) return -1;
    int faceAxis = 1, faceDir = 1;
    DriveFacing(at.parts[carriage], faceAxis, faceDir);
    const Int3 c = DriveCell(at, carriage), back = AxisStep(faceAxis, -faceDir), on = AxisStep(axis < 0 ? 0 : axis, axis < 0 ? 0 : k);
    const int n = own.partAt({ c.x + back.x + on.x, c.y + back.y + on.y, c.z + back.z + on.z });
    if (n < 0 || own.parts[n].type != PartType::GantryShaft) return -1;
    int railAxis = 1, railDir = 1;
    DriveFacing(own.parts[n], railAxis, railDir);
    if (railAxis == faceAxis || (axis >= 0 && railAxis != axis)) return -1;
    axis = railAxis;
    return n;
}

// The rail segment a moving carriage takes its speed from: the nearer of those it overlaps, -1 when one of them is gone.
int RailNear(const Plot& own, const Plot& moving, const Contraption& c) {
    int axis = c.axis;
    const int low = FloorCell(c.progress);
    const int a = RailUnder(own, moving, c.anchor, axis, low), b = RailUnder(own, moving, c.anchor, axis, FloorCell(c.progress + kContraptionUnit - 1));
    return a < 0 || b < 0 ? -1 : (c.progress - low * kContraptionUnit < kContraptionUnit / 2 ? a : b);
}

// How much of the step `by` (under a cell) from `from` the rail allows: the carriage never enters, or goes further into, a
// cell with no rail under it (unless it has none at all left, when it goes either way to be placed).
int RailTravel(const Plot& own, const Plot& at, const Contraption& c, int from, int by) {
    by = std::clamp(from + by, -kGantryReach, kGantryReach) - from;
    if (by == 0) return 0;
    const int low = FloorCell(from), high = FloorCell(from + kContraptionUnit - 1);
    const int cell = by > 0 ? high : low, edge = cell * kContraptionUnit;
    const auto rail = [&](int k) { int axis = c.axis; return RailUnder(own, at, c.anchor, axis, k) >= 0; };
    if (low != high && !rail(cell) && rail(by > 0 ? low : high)) return 0;
    if (by > 0 ? from + by <= edge : from + by >= edge) return by;
    return rail(cell + (by > 0 ? 1 : -1)) ? by : edge - from;
}

// The point of the bearing's axis the body turns about, in plot metres.
Vector3 Pivot(const Plot& own, int drive) {
    const Int3 c = DriveCell(own, drive);
    return { (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + 0.5f) * kCellSize };
}

// (slice c) Is the plot point `pt` on a claim this drive's load may not enter?
bool Claimed(const Planetoid& parent, const Plot& own, const Contraption& c, Vector3 pt) {
    return gContraptionMayEnter && !gContraptionMayEnter(parent, own.toBody(Pivot(own, c.anchor)), own.toBody(pt), c.team);
}

bool OverTop(Vector3 feet, Vector3 lo) { // over cell `lo`: horizontal distance under the radius, height within 10 cm of top
    const float dx = std::max({ lo.x - feet.x, 0.0f, feet.x - (lo.x + kCellSize) });
    const float dz = std::max({ lo.z - feet.z, 0.0f, feet.z - (lo.z + kCellSize) });
    const float top = lo.y + kCellSize;
    return dx * dx + dz * dz < player.radius * player.radius && feet.y >= top - 0.1f && feet.y <= top + 0.1f;
}

// A rider exempted for standing on the moving body still needs headroom above the shifted capsule: a part
// occupying a cell the shifted capsule touches holds the drive.
bool HeadroomBlocked(const Plot& own, const std::vector<char>& ignore, Vector3 shiftedFeet) {
    const int y0 = (int)std::floor((shiftedFeet.y + player.radius) / kCellSize);
    const int y1 = (int)std::floor((shiftedFeet.y + player.height + 0.02f) / kCellSize);
    const int x0 = (int)std::floor((shiftedFeet.x - player.radius) / kCellSize);
    const int x1 = (int)std::floor((shiftedFeet.x + player.radius) / kCellSize);
    const int z0 = (int)std::floor((shiftedFeet.z - player.radius) / kCellSize);
    const int z1 = (int)std::floor((shiftedFeet.z + player.radius) / kCellSize);
    for (int y = y0; y <= y1; ++y)
        for (int x = x0; x <= x1; ++x)
            for (int z = z0; z <= z1; ++z) {
                const int n = own.partAt({ x, y, z });
                if (n < 0 || (n < (int)ignore.size() && ignore[n])) continue;
                if (CapsuleTouches(shiftedFeet, { x * kCellSize, y * kCellSize, z * kCellSize })) return true;
            }
    return false;
}

// (#3839 b) Would the turning body be in something at angle `to`, having come from `from`? Each cell is sampled at its
// centre and eight inset corners; terrain at the centre and the leading face. A cell on the axis turns in place: skipped.
bool BlockedTurn(Scene& world, const Contraption& c, const Planetoid& parent, const Plot& own, const std::vector<Int3>& cells,
                 const std::vector<char>& ignore, uint64_t self, int from, int to) {
    const Vector3 pivot = Pivot(own, c.anchor);
    const std::vector<Vector3> players = FeetIn(world, parent, own);
    for (const Int3& q : cells) {
        const Vector3 rel = Vector3Subtract({ (q.x + 0.5f) * kCellSize, (q.y + 0.5f) * kCellSize, (q.z + 0.5f) * kCellSize }, pivot);
        const float out = c.axis == 0 ? fabsf(rel.y) + fabsf(rel.z) : (c.axis == 1 ? fabsf(rel.x) + fabsf(rel.z) : fabsf(rel.x) + fabsf(rel.y));
        if (out < 0.5f * kCellSize) continue;
        const Vector3 mid = Vector3Add(pivot, Turn(rel, c.axis, Angle(to)));
        const Vector3 was = Vector3Add(pivot, Turn(rel, c.axis, Angle(from)));
        // The player: the cell as a ball around its centre against the capsule's segment.
        for (const Vector3& feet : players) {
            const Vector3 shiftedFeet = Vector3Add(pivot, Turn(Vector3Subtract(feet, pivot), c.axis, Angle(to - c.progress))); // feet already stand at c.progress: only the delta to `to` moves them
            if (OverTop(shiftedFeet, Vector3Subtract(mid, { 0.5f * kCellSize, 0.5f * kCellSize, 0.5f * kCellSize }))) {
                if (HeadroomBlocked(own, ignore, shiftedFeet)) return true;
                continue;
            }
            const float y = std::clamp(mid.y, feet.y + player.radius, feet.y + player.height - player.radius);
            if (Vector3Distance(mid, { feet.x, y, feet.z }) < player.radius + 0.3f) return true;
        }
        if (Claimed(parent, own, c, mid)) return true;
        const Vector3 lead = Vector3Add(mid, Vector3Scale(Vector3Normalize(Vector3Subtract(mid, was)), 0.24f));
        if (Solid(parent, own.toBody(mid)) || Solid(parent, own.toBody(lead))) return true;
        for (int s = 0; s < 9; ++s) {
            const float in = 0.2f;
            const Vector3 corner = s == 8 ? Vector3{ 0, 0, 0 } : Vector3{ (s & 1) ? in : -in, (s & 2) ? in : -in, (s & 4) ? in : -in };
            const Vector3 pt = Vector3Add(mid, Turn(corner, c.axis, Angle(to)));
            const Int3 cell = own.cellAt(pt);
            const int n = own.partAt(cell);
            if (n >= 0 && !(n < (int)ignore.size() && ignore[n])) return true;
            if (own.micro.count(cell)) return true;
            if (OtherTaken(parent, own, pt, self)) return true;
        }
    }
    return false;
}

// (#3839) How much of the signed turn `delta` from angle `from` the body makes: in substeps of at most kBearingSubstep of arc
// at its farthest cell, stopping before the first one that is blocked. At most kBearingSampleBudget cell samples a call, so
// past that the body turns slower, never skipping.
int SweepTurn(Scene& world, const Contraption& c, const Planetoid& parent, const Plot& own, const std::vector<Int3>& cells,
              const std::vector<char>& ignore, uint64_t self, int from, int delta, int* budgetHeld = nullptr) {
    const Vector3 pivot = Pivot(own, c.anchor);
    float reach = 0.0f;
    for (const Int3& q : cells) {
        Vector3 rel = Vector3Subtract({ (q.x + 0.5f) * kCellSize, (q.y + 0.5f) * kCellSize, (q.z + 0.5f) * kCellSize }, pivot);
        (c.axis == 0 ? rel.x : (c.axis == 1 ? rel.y : rel.z)) = 0.0f;
        reach = std::max(reach, Vector3Length(rel) + 0.7f * kCellSize); // its outer corner
    }
    const int span = std::abs(delta), sign = delta < 0 ? -1 : 1;
    if (span == 0) return 0;
    const int parts = std::max(1, (int)std::ceil(reach * std::fabs(Angle(span)) / kBearingSubstep));
    const int step = (span + parts - 1) / parts;
    int most = std::max(1, kBearingSampleBudget / std::max(1, (int)cells.size())), done = 0;
    bool blocked = false;
    for (; most > 0 && done < span; --most) {
        const int next = std::min(span, done + step);
        if (BlockedTurn(world, c, parent, own, cells, ignore, self, from + sign * done, from + sign * next)) { blocked = true; break; }
        done = next;
    }
    if (budgetHeld) *budgetHeld = !blocked && done < span ? 1 : 0;
    return sign * done;
}

int Offset(const Contraption& c, int progress); // defined below: units from the lift pose

// (#3839) Would the body be in something with its cells `offset` units along the axis from `cells` (the lift pose)?
// `own` is the plot the drive stands on; `ignore` marks the parts in it that are the body itself (before the lift).
// `self` is the body's own netId (0 before the lift). `terrainAndPlots` false: only the player (landing).
bool Blocked(Scene& world, const Planetoid& parent, const Plot& own, const std::vector<Int3>& cells, const std::vector<char>& ignore,
             uint64_t self, const Contraption& c, int offset, int sign) {
    const int axis = c.axis;
    const int lo = (int)std::floor((double)offset / kContraptionUnit), hi = (int)std::ceil((double)offset / kContraptionUnit);
    const float shift = (float)offset / kContraptionUnit * kCellSize;
    const std::vector<Vector3> players = FeetIn(world, parent, own);
    for (const Int3& q : cells) {
        for (int k = lo; k <= hi; ++k) {
            const Int3 d = AxisStep(axis, k), to = { q.x + d.x, q.y + d.y, q.z + d.z };
            const int n = own.partAt(to);
            if (n >= 0 && !(n < (int)ignore.size() && ignore[n])) return true;
            if (own.micro.count(to)) return true;
        }
        const Vector3 min = Vector3Add({ q.x * kCellSize, q.y * kCellSize, q.z * kCellSize }, AxisVec(axis, shift));
        const Vector3 mid = Vector3Add(min, { 0.5f * kCellSize, 0.5f * kCellSize, 0.5f * kCellSize });
        for (const Vector3& feet : players) {
            const Vector3 shiftedFeet = Vector3Add(feet, AxisVec(axis, (float)(offset - Offset(c, c.progress)) / kContraptionUnit * kCellSize)); // delta from c.progress only
            if (OverTop(shiftedFeet, min) && HeadroomBlocked(own, ignore, shiftedFeet)) return true; // over this cell: rides, but needs headroom
            if (feet.y < min.y + kCellSize - 0.1f && CapsuleTouches(feet, min)) return true; // feet on top of this shifted cell (within 10 cm) ride, not block
        }
        if (Claimed(parent, own, c, mid)) return true;
        // Terrain: the centre and the leading face. Corners would hold every body that rests on the ground.
        if (Solid(parent, own.toBody(mid)) || Solid(parent, own.toBody(Vector3Add(mid, AxisVec(axis, sign * 0.24f))))) return true;
        // Other plots and bodies sit in their own frames: the centre and eight inset corners.
        for (int s = 0; s < 9; ++s) {
            const float in = 0.2f;
            const Vector3 pt = s == 8 ? mid : Vector3Add(mid, { (s & 1) ? in : -in, (s & 2) ? in : -in, (s & 4) ? in : -in });
            if (OtherTaken(parent, own, pt, self)) return true;
        }
    }
    return false;
}

// Plot axes to Euler angles (as the rocket's vehicle pose).
Vector3 EulerFromBasis(Vector3 ex, Vector3 ey, Vector3 ez) {
    const float r00 = ex.x, r01 = ey.x, r02 = ez.x, r12 = ez.y, r22 = ez.z;
    const float cy = sqrtf(r00 * r00 + r01 * r01);
    const float ay = atan2f(-r02, cy);
    // At +-90 degrees of yaw the other two angles share one axis (a turning bearing passes it): keep az at 0.
    const float az = cy > 1e-4f ? atan2f(r01, r00) : 0.0f;
    const float ax = cy > 1e-4f ? atan2f(r12, r22) : atan2f(ex.y * (r02 < 0.0f ? 1.0f : -1.0f), ey.y);
    return { -ax * RAD2DEG, -ay * RAD2DEG, -az * RAD2DEG };
}

// The units a moving body stands from where it was lifted (signed, along the axis).
int Offset(const Contraption& c, int progress) {
    return (progress - c.from) * c.dir;
}

// (#5665) Where a moving piston record without a `from` field was lifted: the end it is moving away from.
int ImpliedFrom(int state) { return state == kContraptionRetracting ? kPistonStroke : 0; }

// The carrying body's pose: parent x plot frame, moved along the axis. Its local axes are east x, up y, north -z.
void Pose(const Scene& world, const Contraption& c, const Planetoid& parent, const Plot& own, Planetoid& v) {
    Vector3 at{ 0, 0, 0 }, x{ 1, 0, 0 }, y{ 0, 1, 0 }, z{ 0, 0, 1 }; // the moving plot's origin and axes, in `own`'s plot space
    if (c.state == kContraptionTurning) {
        const float a = Angle(c.progress);
        const Vector3 pivot = Pivot(own, c.anchor);
        at = Vector3Subtract(pivot, Turn(pivot, c.axis, a));
        x = Turn(x, c.axis, a); y = Turn(y, c.axis, a); z = Turn(z, c.axis, a);
    } else at = AxisVec(c.axis, (float)Offset(c, c.progress) / kContraptionUnit * kCellSize);
    auto inBody = [&](Vector3 p) { return Vector3Add(Vector3Add(Vector3Scale(own.east, p.x), Vector3Scale(own.up, p.y)), Vector3Scale(own.north, p.z)); };
    v.worldPos = parent.toWorldD(own.origin + DVec3(inBody(at)));
    v.position = (v.worldPos - world.renderOrigin).toFloat();
    v.rotation = EulerFromBasis(parent.dirToWorld(inBody(x)), parent.dirToWorld(inBody(y)), Vector3Negate(parent.dirToWorld(inBody(z))));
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
    if (c.said != why && why) {
        if (gContraptionNotice) gContraptionNotice(why);
        if (gContraptionRefused) gContraptionRefused(c, why);
    }
    c.said = why;
}

// (#5665) A moving piston's travel this sim tick at `speed` milli-RPM, the remainder kept for the next.
int PistonStep(Contraption& c, int speed) {
    static_assert(kSimHz == 60);
    c.carry += std::abs(speed);
    const int n = c.carry / kPistonMilliPerUnit;
    c.carry %= kPistonMilliPerUnit;
    return speed < 0 ? -n : n;
}

// (#5665) How much of `by` from `at` a moving piston body makes: all of it, else up to the cell boundary on the way (a fast
// step must not stop short of a wall it could reach), else nothing. Steps are under half a cell.
int PistonTravel(Scene& world, const Contraption& c, const Planetoid& parent, const Plot& own, const std::vector<Int3>& cells,
                 uint64_t self, int at, int by) {
    static_assert(kPistonMaxMilli / kPistonMilliPerUnit + 1 < kContraptionUnit / 2);
    if (by == 0) return 0;
    const int sign = by > 0 ? c.dir : -c.dir;
    if (!Blocked(world, parent, own, cells, {}, self, c, Offset(c, at + by), sign)) return by;
    const int edge = (by > 0 ? FloorCell(at) + 1 : FloorCell(at - 1)) * kContraptionUnit;
    if (std::abs(edge - at) < std::abs(by) && !Blocked(world, parent, own, cells, {}, self, c, Offset(c, edge), sign)) return edge - at;
    return 0;
}

// (#3839, #5665) A stopped drive's next move towards a whole `unit` (a quarter turn, a cell): the nearest one, or the other
// if the way there is blocked, at most `step` a tick. `sweep(at, by)` gives how much of `by` the body can make from `at`.
template <class Sweep> int Settle(Contraption& c, int unit, int step, const Sweep& sweep) {
    const auto toward = [&](int at, int way) { // way: -1 back, 1 on
        const int past = (at % unit + unit) % unit;
        return past == 0 ? 0 : way * std::min(way < 0 ? past : unit - past, step);
    };
    const int delta = toward(c.progress, c.settle ? c.settle : ((c.progress % unit + unit) % unit < unit / 2 ? -1 : 1));
    if (delta == 0) { c.settle = 0; return 0; }
    const int made = sweep(c.progress, delta), back = delta < 0 ? 1 : -1;
    // Blocked: turn round, but only once what stopped it on that side is gone, so it never rocks between two.
    if (made == 0 && (!c.settle || sweep(c.barred, toward(c.barred, back)) != 0)) c.settle = back, c.barred = c.progress;
    return made;
}

// Idle and its shaft turning the way it can go: take the body off the plot, unless its first step is blocked. `speed` is the
// drive's (a piston's positive one extends).
void TryLift(Scene& world, Contraption& c, Planetoid& parent, Plot& own, int state, int speed) {
    const char* why = nullptr;
    std::vector<int> parts;
    if (!Contraption_BodyParts(own, c.netId, c.anchor, c.progress, parts, &why)) { Tell(c, why); return; }
    std::vector<char> ignore(own.parts.size(), 0);
    for (int i : parts) ignore[i] = 1;
    c.state = state;
    if (state == kContraptionTurning || state == kContraptionSliding) c.progress = 0; // counted from the lift: a loaded record's may be stale
    c.from = state == kContraptionTurning ? 0 : c.progress;
    c.settle = c.carry = 0;
    bool blocked;
    if (state == kContraptionTurning) {
        blocked = SweepTurn(world, c, parent, own, CellsOf(own, parts), ignore, 0, 0, speed) == 0;
    } else {
        const int first = std::max(1, std::abs(speed) / kPistonMilliPerUnit);
        const bool sliding = state == kContraptionSliding;
        const int next = sliding ? (speed > 0 ? first : -first) : std::clamp(c.progress + (speed > 0 ? first : -first), 0, kPistonStroke);
        const int sign = (sliding ? speed > 0 : state == kContraptionExtending) ? c.dir : -c.dir;
        blocked = Blocked(world, parent, own, CellsOf(own, parts), ignore, 0, c, Offset(c, next), sign);
    }
    if (blocked) { c.state = kContraptionIdle; Tell(c, "Something is in the way"); return; }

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
    if (gContraptionEvent) gContraptionEvent(c, false);
}

// Where part `i` of the moving plot goes on `own`: shifted by a piston's travel, or turned by a bearing's quarter turns
// (new orientation; the origin from the turned footprint, which a turn moves differently for each part size).
Part Landed(const Contraption& c, const Plot& own, const Plot& moving, int i) {
    Part p = moving.parts[i];
    if (c.state != kContraptionTurning) {
        const Int3 by = AxisStep(c.axis, Offset(c, c.progress) / kContraptionUnit);
        p.origin = { p.origin.x + by.x, p.origin.y + by.y, p.origin.z + by.z };
        return p;
    }
    const int quarters = (4 - (c.progress / kQuarterTurn) % 4) % 4; // Angle is the negative of progress
    if (quarters == 0) return p;
    const Int3 pivot = DriveCell(own, c.anchor);
    std::vector<std::pair<Int3, CellShape>> fp;
    auto lowest = [&](const Int3& a, const Int3& b) { return Int3{ std::min(a.x, b.x), std::min(a.y, b.y), std::min(a.z, b.z) }; };
    Int3 want{ INT32_MAX, INT32_MAX, INT32_MAX }, have = want;
    Plot::Footprint(p, fp);
    for (const auto& cell : fp) {
        const Int3 d = TurnCell({ cell.first.x - pivot.x, cell.first.y - pivot.y, cell.first.z - pivot.z }, c.axis, quarters);
        want = lowest(want, { pivot.x + d.x, pivot.y + d.y, pivot.z + d.z });
    }
    for (int k = 0; k < quarters; ++k) p.orient = (uint8_t)RotateOrientation(p.orient, c.axis);
    p.origin = { 0, 0, 0 };
    Plot::Footprint(p, fp);
    for (const auto& cell : fp) have = lowest(have, cell.first);
    p.origin = { want.x - have.x, want.y - have.y, want.z - have.z };
    return p;
}

// The moving plot's parts on `own` where the body stands, under their old indices; the body is gone and the drive at rest.
void PutParts(Scene& world, Contraption& c, Plot& own, const Plot& moving, const Planetoid& v) {
    const bool turning = c.state == kContraptionTurning;
    for (int i : c.parts) {
        const Part p = Landed(c, own, moving, i);
        if (!own.restore(i, p)) own.putAt(i, p);
        if (auto it = moving.damage.find(i); it != moving.damage.end()) own.damage[i] = it->second;
        if (auto it = moving.freeX.find(i); it != moving.freeX.end()) own.freeX[i] = it->second;
    }
    world.objects.erase(std::remove_if(world.objects.begin(), world.objects.end(), [&](const auto& o) { return o.get() == &v; }), world.objects.end());
    c.parts.clear();
    c.vehicleNetId = 0;
    c.state = kContraptionIdle;
    c.rate = c.err = 0;
    if (turning || IsCarriage(own, c.anchor)) c.progress = 0; // the parts now stand turned, or further along: the next lift starts here
}

// Put the parts back where the body stands now. False (stay lifted, retry) when there is no room.
bool TryLand(Scene& world, Contraption& c, Planetoid& parent, Plot& own, Planetoid& v) {
    Plot& moving = *v.plots->plots[0];
    for (int i : c.parts) {
        if (i >= (int)own.parts.size() || own.parts[i].type != PartType::Count || !own.canPlace(Landed(c, own, moving, i), true)) return false; // returning parts: a run cell they already shared must not keep them lifted (#6786)
    }
    if (c.state == kContraptionTurning ? BlockedTurn(world, c, parent, own, CellsOf(moving, c.parts), {}, v.netId, c.progress, c.progress)
                                       : Blocked(world, parent, own, CellsOf(moving, c.parts), {}, v.netId, c, Offset(c, c.progress), c.dir)) return false;
    Factory::MoveMachines(v.id, moving.id, parent.id, own.id, c.parts);
    Factory::DropPlot(v.id, moving.id);
    if (gContraptionEvent) gContraptionEvent(c, true);
    PutParts(world, c, own, moving, v);
    return true;
}

// (slice c) A joined client between the host's messages: the body moves at the host's rate, and an eighth of what it is off
// by (at least a unit) is made up each tick.
void Predict(Scene& world, Contraption& c, const Planetoid& parent, const Plot& own, Planetoid& v) {
    const int fix = c.err / 8 != 0 ? c.err / 8 : (c.err > 0) - (c.err < 0);
    c.err -= fix;
    if (c.state == kContraptionTurning) c.progress = (int)(((long long)c.progress + c.rate + fix + 2LL * kFullTurn) % kFullTurn);
    else if (c.state == kContraptionSliding) c.progress += RailTravel(own, *v.plots->plots[0], c, c.progress, PistonStep(c, c.rate) + fix);
    else c.progress = std::clamp(c.progress + PistonStep(c, c.rate) + fix, 0, kPistonStroke);
    Pose(world, c, parent, own, v);
}

// (#6060) The cells of the load's saw heads, as lifted (the moving plot keeps the own plot's coordinates).
std::vector<Int3> SawCells(const Plot& moving, const std::vector<int>& parts) {
    std::vector<int> heads;
    for (int i : parts)
        if (i >= 0 && i < (int)moving.parts.size() && moving.parts[i].type == PartType::SawHead) heads.push_back(i);
    return heads.empty() ? std::vector<Int3>{} : CellsOf(moving, heads);
}

// The centre of the cell `q` with the load at `progress`, in own-plot metres.
Vector3 CellAt(const Plot& own, const Contraption& c, const Int3& q, int progress) {
    const Vector3 mid = { (q.x + 0.5f) * kCellSize, (q.y + 0.5f) * kCellSize, (q.z + 0.5f) * kCellSize };
    if (c.state != kContraptionTurning) return Vector3Add(mid, AxisVec(c.axis, (float)Offset(c, progress) / kContraptionUnit * kCellSize));
    const Vector3 pivot = Pivot(own, c.anchor);
    return Vector3Add(pivot, Turn(Vector3Subtract(mid, pivot), c.axis, Angle(progress)));
}

// (#6060) The saw heads cut what they swept this tick. Trees exist only in loaded tiles, so a machine far from every player
// cuts nothing. A tree on a claim the drive's team may not build on is left.
void Saw(Planetoid& parent, const Plot& own, const Plot& moving, const Contraption& c, int from, int by) {
    if (by == 0 || !parent.trees) return;
    const std::vector<Int3> cells = SawCells(moving, c.parts);
    if (cells.empty()) return;
    const Vector3 first = CellAt(own, c, cells[0], from);
    float range = 0.0f;
    for (const Int3& q : cells)
        range = std::max({ range, Vector3Distance(first, CellAt(own, c, q, from)), Vector3Distance(first, CellAt(own, c, q, from + by)) });
    std::vector<Plant> plants;
    parent.trees->plantsNear(own.toBody(first), range + 10.0f, plants); // (a tree's base: up to ~8 m under the arm) GUESS
    for (uint64_t id : Contraption_SawCuts(own, moving, c, from, by, plants)) {
        const auto it = std::find_if(plants.begin(), plants.end(), [id](const Plant& p) { return p.id == id; });
        if (gContraptionMayEnter && !gContraptionMayEnter(parent, own.toBody(Pivot(own, c.anchor)), it->base, c.team)) continue;
        const Plant felled = *it;
        TerrainTool_PlantRemoved(parent, id, -1.0, false);
        if (gContraptionFelled) gContraptionFelled(parent, felled);
    }
}

} // namespace

std::vector<uint64_t> Contraption_SawCuts(const Plot& own, const Plot& moving, const Contraption& c, int from, int by, const std::vector<Plant>& plants) {
    std::vector<uint64_t> cut;
    const std::vector<Int3> cells = SawCells(moving, c.parts);
    for (const Int3& q : cells) {
        float travel = std::abs(by) / (float)kContraptionUnit * kCellSize;
        if (c.state == kContraptionTurning) {
            Vector3 rel = Vector3Subtract({ (q.x + 0.5f) * kCellSize, (q.y + 0.5f) * kCellSize, (q.z + 0.5f) * kCellSize }, Pivot(own, c.anchor));
            (c.axis == 0 ? rel.x : (c.axis == 1 ? rel.y : rel.z)) = 0.0f;
            travel = Vector3Length(rel) * std::fabs(Angle(by));
        }
        const int steps = std::max(1, (int)std::ceil(travel / (0.5f * kCellSize)));
        for (int k = 0; k <= steps; ++k) {
            const Vector3 head = own.toBody(CellAt(own, c, q, from + (int)((long long)by * k / steps)));
            for (const Plant& p : plants) {
                if (!p.tree() || p.young) continue;
                const float along = std::clamp(Vector3DotProduct(Vector3Subtract(head, p.base), p.up), 0.0f, p.height);
                const float reach = p.radius + 0.5f * kCellSize; // GUESS: the head's half width past the bark
                if (Vector3Distance(head, Vector3Add(p.base, Vector3Scale(p.up, along))) < reach) cut.push_back(p.id);
            }
        }
    }
    std::sort(cut.begin(), cut.end());
    cut.erase(std::unique(cut.begin(), cut.end()), cut.end());
    return cut;
}

bool Contraption_BodyParts(const Plot& pl, uint64_t netId, int drive, int progress, std::vector<int>& out, const char** why) {
    out.clear();
    auto refuse = [&](const char* text) { if (why) *why = text; out.clear(); return false; };
    if (drive < 0 || drive >= (int)pl.parts.size() || !IsContraptionDrive(pl.parts[drive].type)) return refuse("No drive there");
    const bool bearing = pl.parts[drive].type == PartType::Bearing, gantry = pl.parts[drive].type == PartType::GantryCarriage;
    int axis = 1, dir = 1, rail = -1;
    DriveFacing(pl.parts[drive], axis, dir);
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(pl.parts[drive], fp);
    const Int3 at = fp[0].first, step = AxisStep(axis, dir * (1 + (bearing ? 0 : progress / kContraptionUnit)));
    const int front = gantry ? drive : pl.partAt({ at.x + step.x, at.y + step.y, at.z + step.z });
    if (gantry && RailUnder(pl, pl, drive, rail, 0) < 0) return refuse("The carriage needs a gantry shaft behind it");
    if (!gantry && (front < 0 || front == drive || !Conducts(pl.parts[front]))) return refuse("Nothing to move");
    out = ConnectedParts(pl, front, { 0, 1, 2 }, gantry ? -1 : drive); // (the carriage rides; a rail is no full cell, so it stays)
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
        if (i != drive && IsContraptionDrive(p.type) && Contraption_Find(netId, pl.id, i)) return refuse("Another drive is in the load");
        // Free-placed furniture has a sub-cell offset and yaw in the plot's frame, which a turn would not carry.
        if (bearing && pl.freeX.count(i)) return refuse("Free-placed furniture cannot be turned");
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

bool Contraption_Assemble(Plot& pl, uint64_t netId, int anchor, Contraption& out, const char** why, int team) {
    out = Contraption();
    if (const Contraption* have = Contraption_Find(netId, pl.id, anchor)) { out = *have; return true; }
    std::vector<int> parts;
    if (!Contraption_BodyParts(pl, netId, anchor, 0, parts, why)) return false;
    out.plotId = pl.id;
    out.netId = netId;
    out.anchor = anchor;
    DriveFacing(pl.parts[anchor], out.axis, out.dir);
    if (pl.parts[anchor].type == PartType::GantryCarriage) { // it moves along the rail, not its facing
        out.axis = -1; out.dir = 1;
        RailUnder(pl, pl, anchor, out.axis, 0); // (found above)
    }
    out.team = team;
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

void Contraption_ApplyNet(Scene& world, const Contraption& host, bool landed, std::unique_ptr<PlotSet> moving) {
    Planetoid* parent = BodyOf(world, host.netId);
    Plot* own = parent && parent->plots ? parent->plots->byId(host.plotId) : nullptr;
    if (!own || !HasDriveSlot(*own, host.anchor)) return;
    Planetoid* v = BodyOf(world, host.vehicleNetId);
    if (!v) {
        if (!moving || moving->plots.empty()) return; // (progress of a lift this world was never told of)
        Plot& m = *moving->plots[0];
        for (int i : host.parts) if (i < 0 || i >= (int)m.parts.size() || m.parts[i].type == PartType::Count) return;
        SetMovingAxes(m);
        for (int i : host.parts) own->remove(i);
        auto body = MakeBody(std::move(moving), host.vehicleNetId);
        NetId_Note(host.vehicleNetId);
        body->parent = &world.rootObject;
        v = body.get();
        world.objects.push_back(std::move(body));
    }
    if (!v->contraption || !v->plots || v->plots->plots.empty()) return;
    Plot& m = *v->plots->plots[0];
    for (int i : host.parts) if (i < 0 || i >= (int)m.parts.size() || m.parts[i].type == PartType::Count) return;
    Contraption c = host;
    c.err = 0;
    if (const Contraption* have = Contraption_Find(c.netId, c.plotId, c.anchor); have && have->vehicleNetId == c.vehicleNetId && have->state != kContraptionIdle) {
        // Ease from where this body stands: the shortest way round for a bearing, a jump when far off.
        int off = host.progress - have->progress;
        if (c.state == kContraptionTurning) off = (off + kFullTurn + kFullTurn / 2) % kFullTurn - kFullTurn / 2;
        if (std::abs(off) <= (c.state == kContraptionTurning ? kQuarterTurn / 2 : kContraptionUnit)) c.progress = have->progress, c.err = off;
        c.carry = have->carry;
    }
    if (landed) {
        c.progress = host.progress;
        PutParts(world, c, *own, m, *v);
    } else Pose(world, c, *parent, *own, *v);
    Insert(c);
}

bool Contraption_PlotCanLeave(uint64_t netId, uint32_t plotId) {
    for (const Contraption& c : gContraptions)
        if (c.netId == netId && c.plotId == plotId && (c.state != kContraptionIdle || c.progress != 0)) return false;
    return true;
}

bool Contraption_ReleaseMoved(uint64_t netId, uint32_t plotId, const std::vector<int>& moved) {
    if (!Contraption_PlotCanLeave(netId, plotId)) return false;
    for (size_t i = gContraptions.size(); i-- > 0;)
        if (gContraptions[i].netId == netId && gContraptions[i].plotId == plotId &&
            std::find(moved.begin(), moved.end(), gContraptions[i].anchor) != moved.end())
            gContraptions.erase(gContraptions.begin() + (ptrdiff_t)i);
    return true;
}

bool Contraption_ReleasePlot(uint64_t netId, uint32_t plotId) {
    if (!Contraption_PlotCanLeave(netId, plotId)) return false;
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
        if (v && (c.state != kContraptionTurning || HasDriveSlot(*own, c.anchor))) Pose(world, c, *parent, *own, *v);
    }
}

void Contraption_UpdateWorld(Scene& world) {
    for (size_t i = 0; i < gContraptions.size();) {
        Contraption& c = gContraptions[i];
        Planetoid* parent = BodyOf(world, c.netId);
        Plot* own = parent && parent->plots ? parent->plots->byId(c.plotId) : nullptr;
        if (!own) { ++i; continue; } // not loaded: hold
        if (c.state == kContraptionTurning && !HasDriveSlot(*own, c.anchor)) { ++i; continue; } // no axis to turn about: hold
        if (gNetRole == NetRole::Client) { // (slice c) the host moves it
            Planetoid* v = c.state != kContraptionIdle ? BodyOf(world, c.vehicleNetId) : nullptr;
            if (v && v->plots && !v->plots->plots.empty()) Predict(world, c, *parent, *own, *v);
            ++i;
            continue;
        }
        const bool alive = HasDriveSlot(*own, c.anchor) && IsContraptionDrive(own->parts[c.anchor].type);
        if (c.state == kContraptionIdle) {
            if (!alive) { gContraptions.erase(gContraptions.begin() + (ptrdiff_t)i); continue; }
            int go = kContraptionIdle, speed = 0;
            if (own->parts[c.anchor].type == PartType::Bearing) {
                c.progress = 0; // at rest a bearing has no angle: a loaded one must not keep it from being released
                if (DriveSpeed(*parent, *own, c.anchor, speed) && speed != 0) go = kContraptionTurning;
            } else if (own->parts[c.anchor].type == PartType::GantryCarriage) {
                c.progress = 0;
                int axis = -1;
                const int rail = RailUnder(*own, *own, c.anchor, axis, 0);
                if (rail >= 0) c.axis = axis, c.dir = 1; // (the rail may have been laid anew)
                if (rail >= 0 && RailSpeed(*parent, *own, rail, speed) && speed != 0
                    && RailTravel(*own, *own, c, 0, speed > 0 ? 1 : -1) != 0) go = kContraptionSliding; // (at the rail's end: quiet)
            } else {
                // (#5665) At rest a piston stands on a whole cell.
                c.progress = std::min(kPistonStroke, (c.progress + kContraptionUnit / 2) / kContraptionUnit * kContraptionUnit);
                if (PistonSpeed(*parent, *own, c.anchor, speed)) {
                    if (speed > 0 && c.progress < kPistonStroke) go = kContraptionExtending;
                    else if (speed < 0 && c.progress > 0) go = kContraptionRetracting;
                }
            }
            // A lift walks the whole load, so a refused or blocked one is not tried again every tick.
            if (go == kContraptionIdle) c.wait = 0;
            else if (c.wait > 0) --c.wait;
            else {
                TryLift(world, c, *parent, *own, go, speed);
                if (c.state == kContraptionIdle) c.wait = kPistonRetryTicks - 1;
            }
        }
        if (c.state != kContraptionIdle) {
            Planetoid* v = BodyOf(world, c.vehicleNetId);
            if (v && v->plots && !v->plots->plots.empty() && c.state == kContraptionTurning) {
                int speed = 0;
                const bool known = !alive || DriveSpeed(*parent, *own, c.anchor, speed); // a mined drive is a stopped one
                if (c.wait > 0) c.wait = known && speed != 0 ? 0 : c.wait - 1;
                const bool stopped = known && speed == 0 && c.wait == 0;
                static_assert(kSimHz == 60); // per tick, 1 unit of angle is 1 milli-RPM
                if (!stopped) c.settle = 0;
                const std::vector<Int3> cells = CellsOf(*v->plots->plots[0], c.parts);
                int sweepHeld = 0; bool firstSweep = true; // first call is the made move
                const auto sweep = [&](int from, int by) { int held = 0; const int madeSweep = SweepTurn(world, c, *parent, *own, cells, {}, v->netId, from, by, &held); if (firstSweep) { sweepHeld = held; firstSweep = false; } return madeSweep; };
                const int made = stopped ? Settle(c, kQuarterTurn, kBearingSettleStep, sweep) : sweep(c.progress, speed);
                Saw(*parent, *own, *v->plots->plots[0], c, c.progress, made); // (#6060)
                c.progress = (c.progress + made + kFullTurn) % kFullTurn;
                c.rate = made; // a unit a tick is a milli-RPM
                c.budgetHeld = sweepHeld;
                Pose(world, c, *parent, *own, *v);
                if (stopped && c.progress % kQuarterTurn == 0) TryLand(world, c, *parent, *own, *v);
            } else if (v && v->plots && !v->plots->plots.empty()) { // a piston or a gantry
                const bool sliding = c.state == kContraptionSliding;
                const Plot& moving = *v->plots->plots[0];
                // The part the speed is read at: the piston, or the rail under the carriage (which is in the load itself).
                const int shaft = sliding ? RailNear(*own, moving, c) : (alive ? c.anchor : -1);
                int speed = 0;
                const bool known = shaft < 0 || (sliding ? RailSpeed : PistonSpeed)(*parent, *own, shaft, speed); // a mined drive or rail is a stopped one
                if (c.wait > 0) c.wait = known && speed != 0 ? 0 : c.wait - 1;
                const bool stopped = known && speed == 0 && c.wait == 0;
                if (speed != 0 && !sliding) c.state = speed > 0 ? kContraptionExtending : kContraptionRetracting; // the shaft may reverse it
                const std::vector<Int3> cells = CellsOf(moving, c.parts);
                const auto travel = [&](int from, int by) {
                    if (sliding) by = RailTravel(*own, moving, c, from, by);
                    return PistonTravel(world, c, *parent, *own, cells, v->netId, from, by);
                };
                const int was = c.progress;
                if (stopped) {
                    const int made = Settle(c, kContraptionUnit, kPistonSettleStep, travel);
                    c.progress += made;
                    c.rate = made * kPistonMilliPerUnit;
                } else {
                    c.settle = 0;
                    int by = PistonStep(c, speed);
                    if (!sliding) by = std::clamp(c.progress + by, 0, kPistonStroke) - c.progress;
                    const int made = travel(c.progress, by);
                    c.progress += made;
                    c.rate = made == by ? speed : 0;
                }
                Saw(*parent, *own, moving, c, was, c.progress - was); // (#6060)
                Pose(world, c, *parent, *own, *v);
                const bool atEnd = sliding ? speed != 0 && RailTravel(*own, moving, c, c.progress, speed > 0 ? 1 : -1) == 0
                                           : (speed > 0 && c.progress == kPistonStroke) || (speed < 0 && c.progress == 0);
                // Capture ids before TryLand: it may land and remove the vehicle body, so neither `moving` nor `v` is safe after it.
                const uint64_t hostId = parent->id;
                const uint32_t plotId = own->id;
                if ((stopped || atEnd) && c.progress % kContraptionUnit == 0) TryLand(world, c, *parent, *own, *v);
                if (sliding) {
                    // Only while still sliding: after a landing, `moving` is dead, so no RailNear and no travel probe.
                    const int now = c.state == kContraptionSliding ? RailNear(*own, moving, c) : -1; // post-move: the segment under the carriage now, not the one it left
                    const int wanted = c.state == kContraptionSliding && now >= 0 && !stopped && speed != 0 && travel(c.progress, speed > 0 ? 1 : -1) != 0 ? now : -1;
                    if (wanted != c.gantryLoaded) {
                        if (c.gantryLoaded >= 0) Factory::SetGantryRunning(hostId, plotId, c.gantryLoaded, false);
                        c.gantryLoaded = wanted;
                    }
                    // Re-queue `true` every tick: a plot rebuild (RotationPlot::Set) clears running flags, and the dedup above would then suppress the re-set.
                    if (wanted >= 0) Factory::SetGantryRunning(hostId, plotId, wanted, true);
                }
            }
        }
        ++i;
    }
}

static void Contraption_SaveLine(FILE* f, const Contraption& c) {
    fprintf(f, "contraption %llu %u %d %d %d %.6f %d", (unsigned long long)c.netId, c.plotId, c.anchor, c.axis, c.dir, c.Extension(), (int)c.parts.size());
    for (int p : c.parts) fprintf(f, " %d", p);
    fprintf(f, " %d %d %d %llu", c.state, c.progress, c.team, (unsigned long long)c.vehicleNetId);
    // (#5665) A piston lifted part way out; every other line is as before.
    if ((c.state == kContraptionExtending || c.state == kContraptionRetracting) && c.from != ImpliedFrom(c.state)) fprintf(f, " %d", c.from);
    fputc('\n', f);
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
bool Contraption_HoldsPlot(uint64_t bodyNetId, uint32_t plotId) {
    for (const Contraption& c : gContraptions)
        if (c.state != kContraptionIdle && c.plotId == plotId && (bodyNetId == 0 || c.netId == bodyNetId)) return true;
    return false;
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
    if (c.anchor < 0 || n < 0 || n > 4096) return false;
    if (c.dir != 1 && c.dir != -1) return false; // an old-format line must not parse
    if (c.axis < 0 || c.axis > 2) return false;
    c.netId = nid;
    c.plotId = pid;
    c.parts.assign((size_t)n, 0);
    for (int i = 0; i < n; ++i) if (!(is >> c.parts[(size_t)i]) || c.parts[(size_t)i] < 0) return false;
    if (is >> c.state >> c.progress >> c.team >> vid) {
        if (c.state < kContraptionIdle || c.state > kContraptionSliding) return false;
        c.progress = c.state == kContraptionSliding ? std::clamp(c.progress, -kGantryReach, kGantryReach)
                                                    : std::clamp(c.progress, 0, c.state == kContraptionTurning ? kFullTurn - 1 : kPistonStroke);
        if (c.state != kContraptionIdle) c.wait = kBearingLoadGrace; // its shaft has not reported yet
        c.vehicleNetId = vid;
        if (!(is >> c.from)) c.from = ImpliedFrom(c.state);
        c.from = std::clamp(c.from, 0, kPistonStroke) / kContraptionUnit * kContraptionUnit;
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
        // (#3839 d) A save keeps no place for a lifted part's slot, and a gantry's claim check measures from the carriage's.
        if (c.state == kContraptionSliding && IsCarriage(*moving, c.anchor))
            if (Planetoid* p = BodyOf(world, c.netId); p && p->plots)
                if (Plot* own = p->plots->byId(c.plotId); own && HasDriveSlot(*own, c.anchor) && own->parts[c.anchor].type == PartType::Count) {
                    own->parts[c.anchor] = moving->parts[c.anchor];
                    own->parts[c.anchor].type = PartType::Count;
                }
    }
    for (auto& v : gPendingBodies) {
        if (std::none_of(gContraptions.begin(), gContraptions.end(), [&](const Contraption& c) { return c.vehicleNetId == v->netId; })) continue;
        v->parent = &world.rootObject;
        world.objects.push_back(std::move(v));
    }
    gPendingBodies.clear();
    Contraption_Pose(world);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <chrono>
#include <string>
#include "rotationplot.h"
#include "unit_helpers.h"
#include "world.h"

namespace {
constexpr uint64_t kBody = 900;
constexpr int kRigSpeed = 17 * kPistonMilliPerUnit; // 12.75 RPM: a piston moves 17 units a tick

// A body with one plot: a piston facing +x (part 0), a cube in front (part 1) and a part above it (2). `milli` is its
// shaft's speed, positive extending (a bearing's about the plot axis). The
// plot stands `height` m over the ground at the pole; `down` turns its x axis into the ground.
struct Rig {
    Scene& world = UnitTest::FieldOnlyScene();
    Planetoid* body = nullptr;
    Plot* plot = nullptr;
    DVec3 playerWas = player.position;
    int milli = kRigSpeed;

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
        gContraptionSpeed = [this](uint64_t, uint32_t, int drive, int& out) {
            RotationPartMsg m; // a piston's own shaft axis may point either way along the plot's
            const bool piston = drive >= 0 && drive < (int)plot->parts.size() && plot->parts[drive].type == PartType::Piston;
            out = piston && RotationPlot_Describe(plot->parts[drive], drive, m) ? milli * m.axisSign : milli;
            return true;
        };
    }
    ~Rig() {
        gContraptionSpeed = nullptr;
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

TEST(Contraption, ASawHeadCutsTheGrownTreesItSweeps) { // (#6060)
    Rig r; // a plot; its piston stands in for the drive cell at the origin
    Plot moving;
    moving.putAt(1, { PartType::SawHead, { 3, 0, 0 }, 0, 0 }); // 1.5 m from the drive cell's axis
    Contraption c;
    c.anchor = 0; c.axis = 1; c.parts = { 1 }; c.state = kContraptionTurning;
    const Vector3 up = Vector3Normalize(Vector3Subtract(r.plot->toBody({ 0.25f, 1.0f, 0.25f }), r.plot->toBody({ 0.25f, 0.0f, 0.25f })));
    auto tree = [&](uint64_t id, float x, float z) { // metres from the axis
        return Plant{ id, r.plot->toBody({ 0.25f + x, -1.0f, 0.25f + z }), up, 4.0f, 0.3f, 1.0f, 0 };
    };
    const float d = 1.5f * 0.70710678f;
    std::vector<Plant> plants = { tree(4, -1.5f, 0.0f), tree(2, d, d), tree(3, d, -d), tree(5, 4.0f, 0.0f), tree(6, 0.0f, 0.3f) };
    plants.push_back(tree(7, -d, d));  plants.back().young = true;
    plants.push_back(tree(8, -d, -d)); plants.back().variant = kFirstBush;
    EXPECT_EQ(Contraption_SawCuts(*r.plot, moving, c, 0, kFullTurn, plants), (std::vector<uint64_t>{ 2, 3, 4 })) << "the ring, not inside or past it";
    const std::vector<uint64_t> quarter = Contraption_SawCuts(*r.plot, moving, c, 0, kQuarterTurn, plants);
    ASSERT_EQ(quarter.size(), 1u) << "a quarter turn in one step passes one of the two 45 degree trees, and not between samples";
    EXPECT_TRUE(quarter[0] == 2 || quarter[0] == 3);
    EXPECT_NE(Contraption_SawCuts(*r.plot, moving, c, 0, -kQuarterTurn, plants), quarter) << "the other way, the other tree";
    c.state = kContraptionSliding; c.axis = 0; c.dir = 1; // a gantry's load along x: the head from 1.5 m to 4.5 m
    EXPECT_EQ(Contraption_SawCuts(*r.plot, moving, c, 0, 6 * kContraptionUnit, plants), (std::vector<uint64_t>{ 5 }));
    moving.parts[1].type = PartType::Cube;
    EXPECT_TRUE(Contraption_SawCuts(*r.plot, moving, c, 0, 6 * kContraptionUnit, plants).empty()) << "no saw head, nothing cut";
}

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
    r.milli = -2 * kRigSpeed; // the shaft reversed: it goes back
    r.run(100);
    EXPECT_EQ(r.record().progress, 0);
    EXPECT_TRUE(r.cubeAt(1));
    EXPECT_FLOAT_EQ(r.plot->damage.at(1), 0.25f);
}

TEST(Contraption, LiftedPartSharingARunCellLands) {
    Rig r;
    ConduitRun run; run.material = "basic";
    run.points = { { 16, 0, 4 }, { 32, 0, 4 } }; // cells {1,0,0} and {2,0,0}: the lifted cube's start and first step
    ASSERT_EQ(r.plot->addBelt(run), 1);
    ASSERT_TRUE(r.assemble());
    r.run(200);
    EXPECT_EQ(r.record().state, kContraptionIdle);
    EXPECT_EQ(r.world.objects.size(), 1u) << "the moving body is gone: the load landed";
    ASSERT_TRUE(r.cubeAt(3));
    EXPECT_EQ(r.plot->parts[1].material, 1);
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

TEST(Contraption, RiderOnTopOfTheLoadDoesNotBlockIt) {
    Rig r;
    ASSERT_TRUE(r.assemble());
    player.position = r.body->toWorldD(DVec3(r.plot->toBody({1.25f, 0.5f, 0.25f}))); // feet on top of the cube at cell {1,0,0}, whose top is plot y 0.5
    r.run(300);
    EXPECT_TRUE(r.cubeAt(3));
    player.position = DVec3(0.0, -5000.0, 0.0);
}

TEST(Contraption, RiderWithoutHeadroomHoldsTheDrive) {
    Rig r;
    r.plot->place({PartType::Cube, {1, 4, 0}, 0, 0, 0}); // y 2.0-2.5: above head top (0.5 + 1.7 = 2.2), over the load cell
    ASSERT_TRUE(r.assemble());
    player.position = r.body->toWorldD(DVec3(r.plot->toBody({1.25f, 0.5f, 0.25f}))); // feet on the load
    r.run(300);
    EXPECT_LT(r.record().progress, kPistonStroke);
    EXPECT_FALSE(r.cubeAt(3));
    player.position = DVec3(0.0, -5000.0, 0.0);
}

TEST(Contraption, RiderUnderACeilingHoldsTheDrive) {
    Rig r;
    r.plot->place({PartType::Cube, {1, 1, 0}, 0, 0, 0}); // y 0.5-1.0: a ceiling cell directly over the load cell
    ASSERT_TRUE(r.assemble());
    player.position = r.body->toWorldD(DVec3(r.plot->toBody({1.25f, 0.5f, 0.25f})));
    r.run(300);
    EXPECT_LT(r.record().progress, kPistonStroke);
    EXPECT_FALSE(r.cubeAt(3));
    player.position = DVec3(0.0, -5000.0, 0.0);
}

TEST(Contraption, FarOffBystanderDoesNotHoldTheDrive) {
    Rig r;
    r.plot->place({PartType::Cube, {5, 1, 0}, 0, 0, 0}); // over the bystander only
    ASSERT_TRUE(r.assemble());
    player.position = r.body->toWorldD(DVec3(r.plot->toBody({2.75f, 0.5f, 0.25f}))); // under the cube, over no moving cell
    r.run(300);
    EXPECT_TRUE(r.cubeAt(3));
    player.position = DVec3(0.0, -5000.0, 0.0);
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
    r.milli = -2 * kRigSpeed; // the shaft reversed: it comes back
    r.run(100);
    EXPECT_EQ(Contraption_All().size(), 1u);
    EXPECT_TRUE(Contraption_ReleasePlot(kBody, 7u));
    EXPECT_TRUE(Contraption_All().empty()) << "the idle drive is dropped with its plot";
}

TEST(Contraption, ReleaseMovedKeepsStayingDriveDropsLeavingOne) {
    Rig r;
    ASSERT_TRUE(r.assemble()); // piston anchor 0, idle and retracted
    EXPECT_TRUE(Contraption_PlotCanLeave(kBody, 7u));
    EXPECT_TRUE(Contraption_ReleaseMoved(kBody, 7u, std::vector<int>{ 1 })); // cube flies, drive stays
    EXPECT_EQ(Contraption_All().size(), 1u);
    EXPECT_EQ(Contraption_All()[0].anchor, 0);
    EXPECT_TRUE(Contraption_ReleaseMoved(kBody, 7u, std::vector<int>{ 0 })); // drive itself flies
    EXPECT_TRUE(Contraption_All().empty());
    Rig r2;
    ASSERT_TRUE(r2.assemble());
    r2.run(1); // lifted: extended and moving
    EXPECT_FALSE(Contraption_PlotCanLeave(kBody, 7u));
    EXPECT_FALSE(Contraption_ReleaseMoved(kBody, 7u, std::vector<int>{ 0 })) << "refusal drops nothing";
    EXPECT_EQ(Contraption_All().size(), 1u);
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
        for (int i = 0; i < 160; ++i) { r.run(1); if (i == 140) r.milli = -kRigSpeed; s += Describe(r) + "\n"; }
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

namespace {
constexpr int kSpeed = 3600; // milli-RPM: a quarter turn in 250 ticks
// The rig with a bearing facing up: an arm cube above it (1) and one further out along x (2), a chest beyond (3). `milli` is
// its shaft's speed.
struct TurnRig : Rig {
    explicit TurnRig(float height = 60.0f) : Rig(height) {
        milli = kSpeed;
        gContraptionSpeed = [this](uint64_t, uint32_t, int, int& out) { out = milli; return true; };
        plot->north = { 0, 0, -1 }; // as a real plot (up x east): a turning body's pose needs a right-handed frame
        plot->remove(0); plot->remove(1); plot->remove(2);
        plot->parts.clear();
        plot->place({ PartType::Bearing, { 0, 0, 0 }, (uint8_t)RotationPlot_OrientFor({ 0, 1, 0 }), 0 });
        const Int3 d = DriveCell(*plot, 0);
        hub = d;
        plot->place({ PartType::Cube, { d.x, d.y + 1, d.z }, 0, 1, 3 });
        plot->place({ PartType::Cube, { d.x + 1, d.y + 1, d.z }, 0, 2, 5 });
        plot->place(RotationPlot_PartAt(PartType::Chest, { d.x + 2, d.y + 1, d.z }, 0));
    }
    Int3 hub{};
    std::vector<Int3> cellsOf(int part) const {
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(plot->parts[part], fp);
        std::vector<Int3> out;
        for (const auto& c : fp) out.push_back({ c.first.x - hub.x, c.first.y - hub.y, c.first.z - hub.z });
        std::sort(out.begin(), out.end(), [](const Int3& a, const Int3& b) { return std::tie(a.x, a.y, a.z) < std::tie(b.x, b.y, b.z); });
        return out;
    }
    std::vector<std::vector<Int3>> arm() const { return { cellsOf(1), cellsOf(2), cellsOf(3) }; }
    void unpower() { milli = 0; }
};
std::vector<Int3> Turned(std::vector<Int3> cells, int quarters) {
    for (Int3& c : cells) c = TurnCell(c, 1, quarters);
    std::sort(cells.begin(), cells.end(), [](const Int3& a, const Int3& b) { return std::tie(a.x, a.y, a.z) < std::tie(b.x, b.y, b.z); });
    return cells;
}
} // namespace

TEST(Contraption, BearingSettlesToTheNearestQuarterAndLandsTurned) {
    for (const bool over : { false, true }) { // 36 degrees goes back to the start, 54 on to the quarter
        TurnRig r;
        const auto before = r.arm();
        ASSERT_TRUE(r.assemble());
        const int ticks = over ? 150 : 100;
        r.run(ticks);
        EXPECT_EQ(r.record().state, kContraptionTurning);
        EXPECT_EQ(r.record().progress, ticks * kSpeed);
        EXPECT_EQ(r.record().parts, (std::vector<int>{ 1, 2, 3 }));
        r.unpower();
        r.run(12); // 0.2 s at most
        EXPECT_EQ(r.record().state, kContraptionIdle);
        EXPECT_EQ(r.record().progress, 0);
        EXPECT_EQ(r.world.objects.size(), 1u);
        for (int i = 0; i < 3; ++i) EXPECT_EQ(r.cellsOf(i + 1), Turned(before[i], over ? 3 : 0)) << "part " << i + 1;
        EXPECT_EQ(r.plot->parts[1].orient, over ? RotateOrientation(RotateOrientation(RotateOrientation(0, 1), 1), 1) : 0);
        EXPECT_EQ(r.plot->parts[2].material, 2);
        EXPECT_EQ(r.plot->parts[2].tint, 5);
    }
}

TEST(Contraption, BearingTurnsAtItsShaftsSignedSpeedUpToItsLimit) {
    TurnRig r;
    ASSERT_TRUE(r.assemble());
    r.run(10);
    EXPECT_EQ(r.record().progress, 10 * kSpeed) << "6 degrees a second per RPM";
    r.milli = 2 * kSpeed;
    r.run(10);
    EXPECT_EQ(r.record().progress, 30 * kSpeed) << "twice the RPM, twice the rate";
    r.milli = -kSpeed;
    r.run(40);
    EXPECT_EQ(r.record().progress, kFullTurn - 10 * kSpeed) << "a reversed shaft turns it back past the start";
    r.milli = 1000000;
    const int was = r.record().progress;
    r.run(1);
    EXPECT_EQ(r.record().progress, (was + kContraptionMaxRpm * 1000) % kFullTurn) << "256 RPM at most";
    r.run(37); // any angle
    r.unpower();
    r.run(12);
    EXPECT_EQ(r.record().state, kContraptionIdle) << "and it still lands on a quarter";
}

TEST(Contraption, BearingAtFullSpeedIsSweptNotSampled) {
    TurnRig r;
    for (int x = 4; x <= 20; ++x) ASSERT_GE(r.plot->place({ PartType::Cube, { r.hub.x + x, r.hub.y + 1, r.hub.z }, 0, 0 }), 0);
    r.milli = 256000;
    ASSERT_TRUE(r.assemble());
    // One tick is 25.6 degrees: the tip, 10 m out, moves 4.5 m. A post half way along that arc is in neither end pose.
    const float a = 12.8f * PI / 180.0f;
    const Int3 post{ r.hub.x + (int)lroundf(19.0f * cosf(a)), r.hub.y + 1, r.hub.z + (int)lroundf(19.0f * sinf(a)) };
    ASSERT_GE(r.plot->place({ PartType::Cube, post, 0, 0 }), 0);
    r.run(30);
    EXPECT_EQ(r.record().state, kContraptionTurning);
    EXPECT_GT(r.record().progress, 0);
    EXPECT_LT(r.record().progress, 128000) << "held before the post, not past it";
}

TEST(Contraption, ABigBodyAtFullSpeedTurnsSlowerRatherThanSkipping) {
    TurnRig r;
    for (int x = 4; x <= 20; ++x) for (int z = 0; z < 8; ++z) ASSERT_GE(r.plot->place({ PartType::Cube, { r.hub.x + x, r.hub.y + 1, r.hub.z - z }, 0, 0 }), 0);
    r.milli = 256000;
    ASSERT_TRUE(r.assemble());
    r.run(1);
    EXPECT_GT(r.record().progress, 0);
    EXPECT_LT(r.record().progress, 256000) << "the work limit";
}

TEST(Contraption, BearingOverBudgetSetsBudgetHeldOnFirstSweep) { // (#5711) unblocked but past the sample budget: held by budget
    TurnRig r;
    for (int x = 4; x <= 20; ++x) for (int z = 0; z < 8; ++z) ASSERT_GE(r.plot->place({ PartType::Cube, { r.hub.x + x, r.hub.y + 1, r.hub.z - z }, 0, 0 }), 0);
    r.milli = 256000;
    ASSERT_TRUE(r.assemble());
    r.run(1);
    EXPECT_GT(r.record().progress, 0);
    EXPECT_LT(r.record().progress, 256000) << "held short of the full tick by the sample budget";
    EXPECT_EQ(r.record().budgetHeld, 1) << "unblocked, done < span: the first sweep ended on budget";
}

TEST(Contraption, ALoadedTurnWaitsForItsShaftBeforeAStopCounts) {
    TurnRig r;
    ASSERT_TRUE(r.assemble());
    r.run(100);
    const uint64_t vid = r.record().vehicleNetId;
    ASSERT_TRUE(Contraption_LoadLine("contraption 900 7 0 1 1 0.000000 3 1 2 3 3 360000 0 " + std::to_string(vid))); // as a load leaves it
    r.unpower(); // a water wheel not sampled yet
    r.run(kBearingLoadGrace - 1);
    EXPECT_EQ(r.record().progress, 360000) << "held, not snapped";
    r.milli = kSpeed;
    r.run(10);
    EXPECT_EQ(r.record().progress, 360000 + 10 * kSpeed);
    r.unpower();
    r.run(12);
    EXPECT_EQ(r.record().state, kContraptionIdle);
}

// (#3839) The bearing in the rotation graph: a consumer with one port, on its back.
TEST(Contraption, BearingIsARotationConsumerOfFourSuPerRpm) {
    RotationPlot rp;
    std::vector<RotationPartMsg> msgs;
    const int up = RotationPlot_OrientFor({ 0, 1, 0 });
    auto add = [&](PartType t, Int3 at, int orient) {
        RotationPartMsg m;
        ASSERT_TRUE(RotationPlot_Describe(RotationPlot_PartAt(t, at, orient), (int)msgs.size(), m));
        msgs.push_back(m);
    };
    add(PartType::HandCrank, { 0, 0, 0 }, up);                                  // 0: 256 SU at 32 RPM
    add(PartType::Gearbox, { 0, 1, 0 }, 0);                                     // 1: shafts out of its x and y faces
    add(PartType::Bearing, { 0, 2, 0 }, up);                                    // 2: on top
    add(PartType::Bearing, { 1, 1, 0 }, RotationPlot_OrientFor({ 1, 0, 0 }));   // 3 and 4: on its sides, facing away
    add(PartType::Bearing, { -1, 1, 0 }, RotationPlot_OrientFor({ -1, 0, 0 }));
    add(PartType::Bearing, { 1, 0, 0 }, up);                                    // 5: beside the crank: no port there
    rp.Set(msgs);
    rp.Hold(0);
    rp.Step(1);
    EXPECT_EQ(rp.NetOf(2)->demandMilli, 3 * 4 * 32000) << "with nothing on them";
    EXPECT_EQ(std::abs(rp.SpeedMilli(2)), 32000 * 666 / 1000) << "384 of 256 SU: slowed, not stopped";
    EXPECT_EQ(rp.SpeedMilli(5), 0);
    msgs.erase(msgs.begin() + 4);
    rp.Set(msgs);
    rp.Step(1);
    EXPECT_EQ(rp.NetOf(2)->demandMilli, 2 * 4 * 32000);
    EXPECT_EQ(std::abs(rp.SpeedMilli(2)), 32000) << "256 of 256 SU";
    for (int i = 0; i <= kCrankHoldTicks; ++i) rp.Step(1);
    EXPECT_EQ(rp.SpeedMilli(2), 0) << "a stopped shaft is no power";
    EXPECT_EQ(rp.NetOf(2)->demandMilli, 0) << "and loads nothing";
}

TEST(Contraption, BearingQuartersAboutEveryAxisAndAFullTurnReturnsToStart) {
    TurnRig r;
    const auto before = r.arm();
    ASSERT_TRUE(r.assemble());
    r.run(kFullTurn / kSpeed + 10);
    EXPECT_EQ(r.record().progress, 10 * kSpeed) << "the angle wraps";
    r.run(kFullTurn / kSpeed - 20);
    r.unpower();
    r.run(12);
    EXPECT_EQ(r.record().state, kContraptionIdle);
    EXPECT_EQ(r.arm(), before);
    EXPECT_EQ(r.plot->parts[3].orient, 0);
    for (int axis = 0; axis < 3; ++axis) {
        const Int3 unit = axis == 0 ? Int3{ 0, 1, 0 } : Int3{ 1, 0, 0 };
        const Vector3 f = Turn({ (float)unit.x, (float)unit.y, (float)unit.z }, axis, PI / 2.0f);
        const Int3 i = TurnCell(unit, axis, 1);
        EXPECT_NEAR(f.x, (float)i.x, 1e-5f); EXPECT_NEAR(f.y, (float)i.y, 1e-5f); EXPECT_NEAR(f.z, (float)i.z, 1e-5f);
        const int* M = Orientation(RotateOrientation(0, axis));
        EXPECT_EQ((Int3{ M[0] * unit.x + M[1] * unit.y + M[2] * unit.z, M[3] * unit.x + M[4] * unit.y + M[5] * unit.z, M[6] * unit.x + M[7] * unit.y + M[8] * unit.z }), i) << axis;
    }
}

TEST(Contraption, BearingBodyPoseMatchesItsCellsThroughAWholeTurn) {
    TurnRig r;
    ASSERT_TRUE(r.assemble());
    r.run(1);
    const Vector3 cell = { (r.hub.x + 1.5f) * kCellSize, (r.hub.y + 1.5f) * kCellSize, (r.hub.z + 0.5f) * kCellSize };
    for (int i = 0; i < kFullTurn / kSpeed; ++i) { // includes the quarter headings, where the Euler angles fold
        r.run(1);
        const Planetoid* v = Planetoid::findNet(r.record().vehicleNetId);
        ASSERT_NE(v, nullptr);
        const Vector3 pivot = Pivot(*r.plot, 0);
        const Vector3 want = r.plot->toBody(Vector3Add(pivot, Turn(Vector3Subtract(cell, pivot), 1, Angle(r.record().progress))));
        const Vector3 got = r.body->toLocalD(v->toWorldD(DVec3(v->plots->plots[0]->toBody(cell)))).toFloat();
        ASSERT_LT(Vector3Distance(want, got), 0.05f) << "progress " << r.record().progress;
    }
}

TEST(Contraption, BearingFacingAlongANegativeAxisTurnsAsItsShaft) {
    Rig r;
    int milli = kSpeed;
    gContraptionSpeed = [&](uint64_t, uint32_t, int, int& out) { out = milli; return true; };
    r.plot->remove(0); r.plot->remove(2);
    const int drive = r.plot->place(RotationPlot_PartAt(PartType::Bearing, { 0, 0, 0 }, RotationPlot_OrientFor({ -1, 0, 0 })));
    const Int3 hub = DriveCell(*r.plot, drive);
    ASSERT_EQ(hub, (Int3{ 0, 0, 0 }));
    r.plot->remove(1);
    const int near = r.plot->place({ PartType::Cube, { -1, 0, 0 }, 0, 0 });
    const int far = r.plot->place({ PartType::Cube, { -1, 1, 0 }, 0, 0 });
    Contraption c;
    ASSERT_TRUE(Contraption_Assemble(*r.plot, kBody, drive, c));
    r.run(150);
    milli = 0;
    r.run(12);
    EXPECT_EQ(r.record().state, kContraptionIdle);
    EXPECT_EQ(r.plot->partAt({ -1, 0, 0 }), near) << "on the axis: it turns in place";
    const Vector3 want = Turn({ 0.0f, 1.0f, 0.0f }, 0, -PI / 2.0f);
    EXPECT_EQ(r.plot->partAt({ -1, (int)lroundf(want.y), (int)lroundf(want.z) }), far);
}

TEST(Contraption, BearingSavedMidTurnLoadsAndFinishes) {
    TurnRig r;
    const auto before = r.arm();
    ASSERT_TRUE(r.assemble());
    r.run(300);
    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    Contraption_SaveBodies(f);
    r.body->plots->save(f, kBody);
    fflush(f);
    rewind(f);
    Contraption_Reset();
    r.world.objects.resize(1);
    char tok[64] = {};
    ASSERT_EQ(fscanf(f, " %63s", tok), 1);
    ASSERT_TRUE(Contraption_LoadBodyLine(tok, f));
    auto plots = std::make_unique<PlotSet>();
    ASSERT_TRUE(plots->load(f));
    fclose(f);
    r.body->plots = std::move(plots);
    r.plot = r.body->plots->byId(7u);
    ASSERT_NE(r.plot, nullptr);
    r.plot->up = { 0, 1, 0 }; r.plot->east = { 1, 0, 0 }; r.plot->north = { 0, 0, -1 };
    Contraption_LoadDone(r.world);
    ASSERT_EQ(r.world.objects.size(), 2u);
    EXPECT_EQ(r.record().state, kContraptionTurning);
    EXPECT_EQ(r.record().progress, 300 * kSpeed);
    r.run(100); // 144 degrees: on to 180
    r.unpower();
    r.run(12);
    EXPECT_EQ(r.record().state, kContraptionIdle);
    for (int i = 0; i < 3; ++i) EXPECT_EQ(r.cellsOf(i + 1), Turned(before[i], 2)) << "part " << i + 1;
}

TEST(Contraption, BearingSettlesBackWhenTheNearestQuarterIsBlocked) {
    TurnRig r;
    ASSERT_TRUE(r.assemble());
    r.run(150); // 54 degrees: the quarter is nearer
    ASSERT_EQ(r.record().progress, 150 * kSpeed);
    // Clear of the body here, in its way before the quarter.
    ASSERT_GE(r.plot->place({ PartType::Cube, { r.hub.x - 1, r.hub.y + 1, r.hub.z + 2 }, 0, 0 }), 0);
    r.unpower();
    r.run(60);
    EXPECT_EQ(r.record().state, kContraptionIdle);
    EXPECT_EQ(r.plot->parts[3].orient, 0) << "back at the start";
}

TEST(Contraption, BearingBlockedDoesNotSetBudgetHeld) { // (#5711) a blockage, not the sample budget, stops the sweep
    TurnRig r;
    ASSERT_TRUE(r.assemble());
    const Int3 side = TurnCell({ 2, 1, 0 }, 1, 3); // a quarter on, where the chest sweeps
    const int wall = r.plot->place({ PartType::Cube, { r.hub.x + side.x, r.hub.y + side.y, r.hub.z + side.z }, 0, 0 });
    ASSERT_GE(wall, 0);
    r.run(600);
    EXPECT_EQ(r.record().state, kContraptionTurning);
    EXPECT_GT(r.record().progress, 0);
    EXPECT_LT(r.record().progress, kQuarterTurn) << "held short of the wall";
    EXPECT_EQ(r.record().budgetHeld, 0) << "blocked, not budget-held: the last sweep stopped on the wall";
}

TEST(Contraption, BearingStopsAtAPartInItsSweepAndRefusesFreePlacedParts) {
    {
        TurnRig r;
        ASSERT_TRUE(r.assemble());
        const Int3 side = TurnCell({ 2, 1, 0 }, 1, 3); // a quarter on, where the chest sweeps
        const int wall = r.plot->place({ PartType::Cube, { r.hub.x + side.x, r.hub.y + side.y, r.hub.z + side.z }, 0, 0 });
        ASSERT_GE(wall, 0);
        r.run(600);
        EXPECT_EQ(r.record().state, kContraptionTurning);
        const int held = r.record().progress;
        EXPECT_GT(held, 0);
        EXPECT_LT(held, kQuarterTurn);
        EXPECT_LT(held, kQuarterTurn / 2) << "the start is the nearer quarter";
        r.unpower();
        r.run(12);
        EXPECT_EQ(r.record().state, kContraptionIdle) << "back to it, with the wall still there";
        EXPECT_EQ(r.plot->parts[3].orient, 0);
    }
    TurnRig r;
    r.plot->freeX[1] = FreeXform{ 3, 4, 900 };
    const char* why = nullptr;
    EXPECT_FALSE(r.assemble(&why));
    EXPECT_TRUE(why);
}

namespace {
// (#3839 b) Lift, put `block` where a quarter turn would take the arm, and expect the turn to hold short of it; `clear`
// takes it away and the turn goes on.
void ExpectHeldMidTurn(TurnRig& r, const std::function<void()>& block, const std::function<void()>& clear) {
    ASSERT_TRUE(r.assemble());
    r.run(1);
    ASSERT_EQ(r.record().state, kContraptionTurning);
    block();
    r.run(600);
    const int held = r.record().progress;
    EXPECT_GT(held, 0);
    EXPECT_LT(held, kQuarterTurn);
    r.run(50);
    EXPECT_EQ(r.record().progress, held);
    clear();
    r.run(5);
    EXPECT_GT(r.record().progress, held);
}
// The cell the chest reaches a quarter turn on.
Int3 AQuarterOn(const TurnRig& r) {
    const Int3 d = TurnCell({ 2, 1, 0 }, 1, 3);
    return { r.hub.x + d.x, r.hub.y + d.y, r.hub.z + d.z };
}
} // namespace

TEST(Contraption, BearingHoldsForThePlayerMidTurn) {
    TurnRig r;
    const Int3 c = AQuarterOn(r);
    const Vector3 feet = { (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize - 0.5f, (c.z + 0.5f) * kCellSize };
    ExpectHeldMidTurn(r, [&] { player.position = r.body->toWorldD(DVec3(r.plot->toBody(feet))); },
                      [&] { player.position = DVec3(0.0, -5000.0, 0.0); });
}

TEST(Contraption, BearingHoldsForMicroblocksMidTurn) {
    TurnRig r;
    const Int3 c = AQuarterOn(r);
    ExpectHeldMidTurn(r, [&] { r.plot->micro[c]; }, [&] { r.plot->micro.erase(c); });
}

TEST(Contraption, BearingHoldsForAnotherPlotMidTurn) {
    TurnRig r;
    Plot* other = r.body->plots->createAt(8u, r.plot->origin.toFloat());
    other->origin = r.plot->origin;
    other->east = r.plot->east; other->up = r.plot->up; other->north = r.plot->north;
    const Int3 c = AQuarterOn(r);
    int wall = -1;
    ExpectHeldMidTurn(r, [&] { wall = other->place({ PartType::Cube, c, 0, 0 }); }, [&] { other->remove(wall); });
}

TEST(Contraption, BearingHoldsForTerrainMidTurn) {
    TurnRig r(0.9f);
    // The plot stands on its side: the arm starts level and a quarter turn would take it 1.5 m down, into the ground.
    r.plot->up = { 1, 0, 0 }; r.plot->east = { 0, 0, -1 }; r.plot->north = { 0, 1, 0 };
    r.milli = -kSpeed; // the way down
    ASSERT_TRUE(r.assemble());
    r.run(600);
    ASSERT_EQ(r.record().state, kContraptionTurning);
    const int held = r.record().progress;
    EXPECT_GT(held, kFullTurn - kQuarterTurn);
    r.run(50);
    EXPECT_EQ(r.record().progress, held);
}

TEST(Contraption, LoadedAnchorAndStaleAngleAreNotTrusted) {
    TurnRig r;
    EXPECT_FALSE(Contraption_LoadLine("contraption 900 7 -1 1 1 0.000000 0 0 0 0 0"));
    EXPECT_TRUE(Contraption_All().empty());
    // An idle record that names no part is dropped without a read past the parts.
    ASSERT_TRUE(Contraption_LoadLine("contraption 900 7 999999 1 1 0.000000 0 0 0 0 0"));
    r.run(1);
    EXPECT_TRUE(Contraption_All().empty());
    // An idle bearing with a stale angle starts from 0.
    ASSERT_TRUE(Contraption_LoadLine("contraption 900 7 0 1 1 0.500000 0 0 1024 0 0"));
    r.run(1);
    EXPECT_EQ(r.record().state, kContraptionTurning);
    EXPECT_EQ(r.record().progress, kSpeed);
    // A turning record that names no part holds: the body stays.
    const uint64_t vid = r.record().vehicleNetId;
    Contraption_Reset();
    ASSERT_TRUE(Contraption_LoadLine("contraption 900 7 999999 1 1 0.000000 1 1 3 400 0 " + std::to_string(vid)));
    r.run(10);
    ASSERT_EQ(Contraption_All().size(), 1u);
    EXPECT_EQ(r.record().state, kContraptionTurning);
    EXPECT_EQ(r.record().progress, 400);
    EXPECT_EQ(r.world.objects.size(), 2u);
}

TEST(Contraption, ABearingIsNotReleasedMidTurnAndItsBodyFollowsASpinningParent) {
    TurnRig r;
    ASSERT_TRUE(r.assemble());
    r.body->spin = { 30.0f, 0.0f, 0.0f };
    r.run(kFullTurn / kSpeed); // the angle has wrapped to 0: still moving
    ASSERT_EQ(r.record().state, kContraptionTurning);
    ASSERT_EQ(r.record().progress, 0);
    Contraption c = r.record();
    EXPECT_FALSE(Contraption_Disassemble(*r.plot, c));
    EXPECT_FALSE(Contraption_ReleasePlot(kBody, 7u));
    const Planetoid* v = Planetoid::findNet(r.record().vehicleNetId);
    ASSERT_NE(v, nullptr);
    const DVec3 was = v->worldPos;
    advanceBodies(r.world, 1.0f);
    Contraption_Pose(r.world);
    EXPECT_LT((v->worldPos - r.body->toWorldD(r.plot->origin)).length(), 1e-3);
    EXPECT_GT((v->worldPos - was).length(), 1.0) << "the parent did turn";
}

TEST(Contraption, ADamagedBearingRecordIsNotTrustedByThePoseOrTheRelease) {
    TurnRig r;
    // Idle with an angle: released like any bearing at rest.
    r.unpower();
    ASSERT_TRUE(Contraption_LoadLine("contraption 900 7 0 1 1 0.500000 0 0 1024 0 0"));
    r.run(1);
    Contraption c = r.record();
    EXPECT_TRUE(Contraption_Disassemble(*r.plot, c));
    // Turning with no body: idle again after the load.
    ASSERT_TRUE(Contraption_LoadLine("contraption 900 7 0 1 1 0.000000 1 1 3 400 0 12345"));
    Contraption_LoadDone(r.world);
    EXPECT_EQ(r.record().state, kContraptionIdle);
    EXPECT_EQ(r.record().progress, 0);
    // Turning with a drive index the plot does not have: the pose leaves it alone.
    Contraption_Reset();
    r.milli = kSpeed;
    ASSERT_TRUE(r.assemble());
    r.run(10);
    const uint64_t vid = r.record().vehicleNetId;
    Contraption_Reset();
    ASSERT_TRUE(Contraption_LoadLine("contraption 900 7 999999 1 1 0.000000 1 1 3 400 0 " + std::to_string(vid)));
    const DVec3 was = Planetoid::findNet(vid)->worldPos;
    Contraption_Pose(r.world);
    EXPECT_EQ((Planetoid::findNet(vid)->worldPos - was).length(), 0.0);
}

// (slice c) What a host sends about its one drive: the record as it stands, with the moving plot for a lift.
namespace {
struct Sent { Contraption c; std::unique_ptr<PlotSet> moving; bool landed; };
std::vector<Sent>* gSent = nullptr;
void Record(const Contraption& c, bool landed) {
    Sent s{ c, nullptr, landed };
    if (!landed) {
        FILE* f = UnitTest::ScratchFile();
        const Planetoid* v = Planetoid::findNet(c.vehicleNetId);
        v->plots->save(f, v->netId);
        rewind(f);
        s.moving = std::make_unique<PlotSet>();
        EXPECT_TRUE(s.moving->load(f));
        fclose(f);
    }
    gSent->push_back(std::move(s));
}
struct Hosting {
    const NetRole was = gNetRole;
    std::vector<Sent> sent;
    Hosting() { gNetRole = NetRole::Host; gSent = &sent; gContraptionEvent = Record; }
    ~Hosting() { gNetRole = was; gSent = nullptr; gContraptionEvent = nullptr; gContraptionPlayers = nullptr; gContraptionMayEnter = nullptr; }
};
} // namespace

TEST(Contraption, AHostLiftsAndAClientsCopyFollowsItToTheSameParts) {
    Hosting host;
    Contraption mid;
    {
        Rig r;
        ASSERT_TRUE(r.assemble());
        r.run(30);
        ASSERT_EQ(r.record().state, kContraptionExtending) << "a host lifts";
        mid = r.record();
        r.run(200);
        ASSERT_TRUE(r.cubeAt(3));
    }
    ASSERT_EQ(host.sent.size(), 2u);
    EXPECT_FALSE(host.sent[0].landed);
    EXPECT_TRUE(host.sent[1].landed);
    EXPECT_EQ(mid.rate, kRigSpeed);
    Rig r;
    gNetRole = NetRole::Client;
    Contraption lift = host.sent[0].c;
    lift.rate = mid.rate;
    Contraption_ApplyNet(r.world, lift, false, std::move(host.sent[0].moving));
    ASSERT_EQ(r.world.objects.size(), 2u);
    EXPECT_EQ(r.plot->parts[1].type, PartType::Count);
    r.run(29);
    EXPECT_NEAR(r.record().progress, mid.progress, 2 * 17) << "it moves at the host's rate";
    Contraption ahead = r.record();
    ahead.progress += 80;
    ahead.rate = 0;
    Contraption_ApplyNet(r.world, ahead, false, nullptr);
    r.run(1);
    EXPECT_EQ(r.record().progress, ahead.progress - 80 + 10) << "eased, not jumped";
    r.run(60);
    EXPECT_EQ(r.record().progress, ahead.progress);
    Contraption_ApplyNet(r.world, host.sent[1].c, true, nullptr);
    EXPECT_EQ(r.world.objects.size(), 1u);
    EXPECT_EQ(r.record().state, kContraptionIdle);
    EXPECT_TRUE(r.cubeAt(3));
    EXPECT_EQ(r.plot->parts[1].tint, 3);
}

TEST(Contraption, AClientsCopyOfABearingLandsTurnedAsTheHosts) {
    Hosting host;
    std::vector<std::vector<Int3>> want;
    {
        TurnRig r;
        ASSERT_TRUE(r.assemble());
        r.run(150); // 54 degrees: it settles on the quarter
        r.unpower();
        r.run(20);
        ASSERT_EQ(r.record().state, kContraptionIdle);
        want = r.arm();
    }
    ASSERT_EQ(host.sent.size(), 2u);
    TurnRig r;
    gNetRole = NetRole::Client;
    ASSERT_NE(r.arm(), want);
    Contraption_ApplyNet(r.world, host.sent[0].c, false, std::move(host.sent[0].moving));
    r.run(5);
    Contraption_ApplyNet(r.world, host.sent[1].c, true, nullptr);
    EXPECT_EQ(r.arm(), want);
    EXPECT_EQ(r.world.objects.size(), 1u);
}

TEST(Contraption, AHostsLoadStopsAtAJoinedPlayerAndAtAClaimItMayNotEnter) {
    Hosting host;
    for (const bool claim : { false, true }) {
        Rig r;
        const Vector3 wall = r.plot->toBody({ 2.4f, -0.5f, 0.25f });
        if (claim) gContraptionMayEnter = [&](const Planetoid&, Vector3, Vector3 at, int team) { return team == 5 || Vector3Distance(at, r.plot->toBody({ 0.25f, 0.25f, 0.25f })) < 0.9f; };
        else gContraptionPlayers = [=](uint64_t) { return std::vector<Vector3>{ wall }; };
        ASSERT_TRUE(r.assemble());
        r.run(300);
        EXPECT_EQ(r.record().state, kContraptionExtending) << claim;
        EXPECT_LT(r.record().progress, kPistonStroke) << claim;
        EXPECT_EQ(r.record().rate, 0) << claim;
        gContraptionPlayers = nullptr;
        gContraptionMayEnter = nullptr;
        r.run(200);
        EXPECT_TRUE(r.cubeAt(3)) << claim;
    }
}

namespace {
// (#5665) Lifts, runs `ticks` ticks and stops the shaft for long enough to settle.
void StopAfter(Rig& r, int ticks) {
    ASSERT_TRUE(r.assemble());
    r.run(ticks);
    ASSERT_EQ(r.record().state, kContraptionExtending);
    r.milli = 0;
    r.run(13);
}
std::string SavedLines() {
    FILE* f = UnitTest::ScratchFile();
    if (!f) return {};
    Contraption_Save(f);
    fflush(f);
    rewind(f);
    std::string text;
    char buf[256];
    while (fgets(buf, sizeof buf, f)) text += buf;
    fclose(f);
    return text;
}
} // namespace

TEST(Contraption, PistonMovesAtItsShaftsSpeedUpToItsLimits) {
    Rig r;
    r.milli = 6000; // 8 units a tick
    ASSERT_TRUE(r.assemble());
    r.run(30);
    EXPECT_EQ(r.record().progress, 30 * 8);
    r.milli = 12000;
    r.run(30);
    EXPECT_EQ(r.record().progress, 30 * 8 + 30 * 16) << "twice the RPM, twice the rate";
    r.milli = 1000; // 1.333 units a tick: the remainder is kept
    r.run(3);
    EXPECT_EQ(r.record().progress, 720 + 4);
    r.milli = -6000;
    r.run(10);
    EXPECT_EQ(r.record().progress, 724 - 80) << "a reversed shaft draws it back";
    EXPECT_EQ(r.record().state, kContraptionRetracting);
    r.milli = 1000000;
    const int was = r.record().progress;
    r.run(3);
    EXPECT_EQ(r.record().progress - was, 3 * kPistonMaxMilli / kPistonMilliPerUnit) << "0.49 m per 1/20 s at most";
}

TEST(Contraption, PistonStoppedPlacesAtTheNearestCellAndGoesOnFromThere) {
    {
        Rig r;
        StopAfter(r, 20); // 340 units: back to the start
        EXPECT_EQ(r.record().state, kContraptionIdle);
        EXPECT_EQ(r.record().progress, 0);
        EXPECT_TRUE(r.cubeAt(1));
    }
    Rig r;
    StopAfter(r, 50); // 850 units: on to one cell
    EXPECT_EQ(r.record().state, kContraptionIdle);
    EXPECT_EQ(r.record().progress, kContraptionUnit);
    EXPECT_TRUE(r.cubeAt(2));
    EXPECT_EQ(r.world.objects.size(), 1u);
    EXPECT_FALSE(Contraption_ReleasePlot(kBody, 7u)) << "part way out is still extended";
    r.run(100);
    EXPECT_EQ(r.record().state, kContraptionIdle) << "a stopped shaft brings nothing back";
    r.milli = kRigSpeed;
    r.run(1);
    EXPECT_EQ(r.record().state, kContraptionExtending);
    r.run(100);
    EXPECT_TRUE(r.cubeAt(3));
    r.milli = -kRigSpeed;
    r.run(200);
    EXPECT_EQ(r.record().progress, 0);
    EXPECT_TRUE(r.cubeAt(1));
    EXPECT_EQ(r.record().state, kContraptionIdle);
    r.run(20);
    EXPECT_EQ(r.record().state, kContraptionIdle) << "at its start a retracting shaft has nothing to do";
}

TEST(Contraption, AFastPistonStillReachesAWall) {
    Rig r;
    r.milli = 256000; // about a third of a cell a tick
    ASSERT_TRUE(r.assemble());
    r.run(1);
    const int wall = r.plot->place({ PartType::Cube, { 3, 0, 0 }, 0, 0 });
    r.run(20);
    EXPECT_EQ(r.record().progress, kContraptionUnit) << "flush, not short of it";
    r.milli = 0;
    r.run(1);
    EXPECT_EQ(r.record().state, kContraptionIdle);
    EXPECT_TRUE(r.cubeAt(2));
    EXPECT_GE(wall, 0);
}

TEST(Contraption, AStoppedPistonWithNoRoomStaysLiftedAndRetries) {
    Rig r;
    ASSERT_TRUE(r.assemble());
    r.run(50); // 850: the body overlaps cells 1 and 2
    const int wall = r.plot->place({ PartType::Cube, { 2, 0, 0 }, 0, 0 });
    r.milli = 0;
    r.run(100);
    EXPECT_EQ(r.record().state, kContraptionExtending);
    EXPECT_EQ(r.record().progress, 850);
    r.plot->remove(wall);
    r.run(30);
    EXPECT_EQ(r.record().state, kContraptionIdle) << "as the bearing: it goes the way it tried last";
    EXPECT_TRUE(r.cubeAt(1));
}

TEST(Contraption, APistonHoldsWhileItsSpeedIsUnknownAndAMinedOneSettles) {
    Rig r;
    ASSERT_TRUE(r.assemble());
    r.run(50);
    gContraptionSpeed = [](uint64_t, uint32_t, int, int&) { return false; };
    r.run(100);
    EXPECT_EQ(r.record().progress, 850);
    EXPECT_EQ(r.record().state, kContraptionExtending);
    r.plot->remove(0);
    r.run(20);
    ASSERT_EQ(r.world.objects.size(), 1u);
    EXPECT_TRUE(r.cubeAt(2));
}

// (#5665) A record as the fixed-speed piston wrote it, caught on its way back, on a piston with no shaft on its new ports.
TEST(Contraption, AnOldMidReturnRecordSettlesToTheNearestCellWithNothingLost) {
    for (const bool noRoom : { false, true }) {
        Rig r;
        r.plot->damage[1] = 0.25f;
        ASSERT_TRUE(r.assemble());
        r.run(200);
        ASSERT_TRUE(r.cubeAt(3));
        r.milli = -kRigSpeed;
        r.run(10);
        const uint64_t vid = r.record().vehicleNetId;
        r.milli = 0;
        ASSERT_TRUE(Contraption_LoadLine("contraption 900 7 0 0 1 0.684000 1 1 2 1400 0 " + std::to_string(vid)));
        const int wall = noRoom ? r.plot->place({ PartType::Cube, { 2, 0, 0 }, 0, 0 }) : -1;
        r.run(kBearingLoadGrace - 1);
        EXPECT_EQ(r.record().progress, 1400) << "held while its shaft may not have reported";
        r.run(30);
        if (noRoom) {
            EXPECT_EQ(r.record().state, kContraptionRetracting);
            EXPECT_EQ(r.world.objects.size(), 2u) << "lifted, not dropped";
            r.plot->remove(wall);
            r.run(30);
        }
        EXPECT_EQ(r.record().state, kContraptionIdle);
        EXPECT_EQ(r.record().progress, noRoom ? kPistonStroke : kContraptionUnit); // blocked both ways: the last way tried
        EXPECT_EQ(r.world.objects.size(), 1u);
        EXPECT_TRUE(r.cubeAt(noRoom ? 3 : 2));
        EXPECT_EQ(r.plot->parts[1].material, 1);
        EXPECT_FLOAT_EQ(r.plot->damage.at(1), 0.25f);
    }
}

TEST(Contraption, ALiftFromPartWayOutIsSavedAndLoads) {
    Rig r;
    StopAfter(r, 50);
    ASSERT_TRUE(r.cubeAt(2));
    EXPECT_EQ(SavedLines(), "contraption 900 7 0 0 1 0.500000 0 0 1024 0 0\n") << "an idle line is as before";
    r.milli = kRigSpeed;
    r.run(10);
    const uint64_t vid = r.record().vehicleNetId;
    const std::string line = SavedLines();
    EXPECT_EQ(line, "contraption 900 7 0 0 1 0.583008 1 1 1 1194 0 " + std::to_string(vid) + " 1024\n");
    ASSERT_TRUE(Contraption_LoadLine(line));
    r.run(100);
    EXPECT_EQ(r.record().state, kContraptionIdle);
    EXPECT_TRUE(r.cubeAt(3)) << "lifted from one cell out, landed two cells out";
}

// (#5665) The piston in the rotation graph: a shaft line through two sides, 4 SU per RPM.
TEST(Contraption, PistonIsARotationConsumerWithAShaftThroughItsSides) {
    RotationPlot rp;
    std::vector<RotationPartMsg> msgs;
    const int up = RotationPlot_OrientFor({ 0, 1, 0 });
    auto add = [&](PartType t, Int3 at, int orient) {
        RotationPartMsg m;
        ASSERT_TRUE(RotationPlot_Describe(RotationPlot_PartAt(t, at, orient), (int)msgs.size(), m));
        msgs.push_back(m);
    };
    // The piston faces +x, so its shaft runs along one of y or z.
    const int facing = RotationPlot_OrientFor({ 1, 0, 0 });
    const int* M = Orientation(facing);
    const Int3 side{ std::abs(M[0]), std::abs(M[3]), std::abs(M[6]) };
    ASSERT_EQ(side.x, 0);
    const int shaft = RotationPlot_OrientFor(side);
    add(PartType::HandCrank, { 0, 0, 0 }, shaft);                       // 0
    add(PartType::Piston, side, facing);                                // 1
    add(PartType::Shaft, { 2 * side.x, 2 * side.y, 2 * side.z }, shaft); // 2: out of the other side
    add(PartType::Shaft, { 1, side.y, side.z }, RotationPlot_OrientFor({ 1, 0, 0 })); // 3: in front
    add(PartType::Shaft, { -1, side.y, side.z }, RotationPlot_OrientFor({ 1, 0, 0 })); // 4: behind
    rp.Set(msgs);
    rp.Hold(0);
    rp.Step(1);
    EXPECT_EQ(rp.NetOf(1)->demandMilli, 4 * 32000) << "with nothing on it";
    EXPECT_EQ(std::abs(rp.SpeedMilli(1)), 32000);
    EXPECT_EQ(std::abs(rp.SpeedMilli(2)), 32000) << "one shaft line, both ends";
    EXPECT_EQ(rp.SpeedMilli(3), 0) << "no port in front";
    EXPECT_EQ(rp.SpeedMilli(4), 0) << "nor behind";
    for (int i = 0; i <= kCrankHoldTicks; ++i) rp.Step(1);
    EXPECT_EQ(rp.NetOf(1)->demandMilli, 0) << "a stopped shaft loads nothing";
}

namespace {
// (#3839 d) A rail along +x from cell 0 to `end`, a carriage on top of cell `at` facing up (0) and a cube on it (1).
struct GantryRig : Rig {
    int carriage = 0, cube = 1;
    explicit GantryRig(int end = 6, int at = 0) {
        plot->remove(0); plot->remove(1); plot->remove(2);
        plot->parts.clear();
        carriage = plot->place(RotationPlot_PartAt(PartType::GantryCarriage, { at, 1, 0 }, RotationPlot_OrientFor({ 0, 1, 0 })));
        cube = plot->place({ PartType::Cube, { at, 2, 0 }, 0, 1, 3 });
        for (int x = 0; x <= end; ++x) rail(x);
        gContraptionSpeed = [this](uint64_t, uint32_t, int, int& out) { out = milli; return true; };
    }
    int rail(int x) { return plot->place(RotationPlot_PartAt(PartType::GantryShaft, { x, 0, 0 }, RotationPlot_OrientFor({ 1, 0, 0 }))); }
    bool engage(const char** why = nullptr) { Contraption c; return Contraption_Assemble(*plot, kBody, carriage, c, why); }
    bool loadAt(int x) const { return plot->partAt({ x, 1, 0 }) == carriage && plot->partAt({ x, 2, 0 }) == cube; }
};
} // namespace

TEST(Contraption, GantryRidesToTheRailsEndAndBack) {
    GantryRig r;
    r.plot->damage[r.cube] = 0.25f;
    ASSERT_TRUE(r.engage());
    r.run(30);
    EXPECT_EQ(r.record().state, kContraptionSliding);
    EXPECT_EQ(r.record().progress, 30 * 17) << "the piston's speed per RPM";
    EXPECT_EQ(r.record().parts, (std::vector<int>{ r.carriage, r.cube })) << "the carriage rides, the rail stays";
    r.run(600);
    EXPECT_EQ(r.record().state, kContraptionIdle) << "the shaft still turns: the rail's end places it";
    EXPECT_EQ(r.record().progress, 0);
    EXPECT_EQ(r.world.objects.size(), 1u);
    ASSERT_TRUE(r.loadAt(6));
    EXPECT_EQ(r.plot->parts[r.cube].tint, 3);
    EXPECT_FLOAT_EQ(r.plot->damage.at(r.cube), 0.25f);
    r.milli = -2 * kRigSpeed;
    r.run(600);
    EXPECT_TRUE(r.loadAt(0));
    EXPECT_EQ(r.record().state, kContraptionIdle);
}

TEST(Contraption, GantryLoadsOnlyTheSegmentUnderAMovingCarriage) {
    GantryRig r;
    auto queued = [&](int x) { return Factory::GantryRunningQueued(r.body->id, r.plot->id, r.plot->partAt({ x, 0, 0 })); };
    ASSERT_TRUE(r.engage());
    r.run(10); // progress 170: still over cell 0
    EXPECT_EQ(queued(0), 1);
    EXPECT_EQ(r.record().gantryLoaded, r.plot->partAt({ 0, 0, 0 }));
    r.run(21); // progress 527: over cell 1, cell 0 behind
    EXPECT_EQ(queued(0), 0);
    EXPECT_EQ(queued(1), 1);
    const int wall = r.plot->place({ PartType::Cube, { 4, 2, 0 }, 0, 0 });
    r.run(600); // flush against the wall at 3 * kContraptionUnit
    EXPECT_EQ(r.record().state, kContraptionSliding);
    EXPECT_EQ(r.record().progress, 3 * kContraptionUnit);
    EXPECT_EQ(queued(3), 0); // blocked: off, though the shaft still turns
    EXPECT_EQ(r.record().gantryLoaded, -1);
    r.plot->remove(wall);
    r.run(600); // rides to the end and lands
    EXPECT_EQ(r.record().state, kContraptionIdle);
    EXPECT_TRUE(r.loadAt(6));
    EXPECT_EQ(queued(6), 0); // landing cleared the last segment
    EXPECT_EQ(queued(3), 0);
    EXPECT_EQ(r.record().gantryLoaded, -1);
}

TEST(Contraption, GantryPlacesOnTheNearestCellWhenTheShaftStopsOrTheRailGoes) {
    for (const bool mined : { false, true }) {
        GantryRig r;
        ASSERT_TRUE(r.engage());
        r.run(100); // 1700 units: 1.66 cells
        if (mined) for (int x = 2; x <= 6; ++x) r.plot->remove(r.plot->partAt({ x, 0, 0 }));
        else r.milli = 0;
        r.run(200);
        EXPECT_EQ(r.record().state, kContraptionIdle) << mined;
        EXPECT_TRUE(r.loadAt(mined ? 1 : 2)) << mined << ": never past the last rail";
    }
}

TEST(Contraption, GantryHoldsAtAPartAndRefusesWithoutARail) {
    {
        GantryRig r;
        ASSERT_TRUE(r.engage());
        const int wall = r.plot->place({ PartType::Cube, { 4, 2, 0 }, 0, 0 });
        r.run(600);
        EXPECT_EQ(r.record().state, kContraptionSliding);
        EXPECT_EQ(r.record().progress, 3 * kContraptionUnit) << "flush against it";
        r.plot->remove(wall);
        r.run(600);
        EXPECT_TRUE(r.loadAt(6));
    }
    GantryRig r;
    for (int x = 0; x <= 6; ++x) r.plot->remove(r.plot->partAt({ x, 0, 0 }));
    const char* why = nullptr;
    EXPECT_FALSE(r.engage(&why));
    EXPECT_STREQ(why, "The carriage needs a gantry shaft behind it");
}

TEST(Contraption, GantrySavedMidRideTheOtherWayLoadsAndFinishes) {
    GantryRig r(6, 6);
    r.milli = -kRigSpeed;
    ASSERT_TRUE(r.engage());
    r.run(100);
    ASSERT_EQ(r.record().progress, -100 * 17);
    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    Contraption_SaveBodies(f);
    r.body->plots->save(f, kBody);
    const std::string line = SavedLines();
    fflush(f);
    rewind(f);
    Contraption_Reset();
    r.world.objects.resize(1);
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
    ASSERT_TRUE(Contraption_LoadLine(line)); // (the plot section's line)
    Contraption_LoadDone(r.world);
    ASSERT_EQ(r.world.objects.size(), 2u);
    EXPECT_EQ(r.record().state, kContraptionSliding);
    EXPECT_EQ(r.record().progress, -100 * 17);
    r.run(600);
    EXPECT_EQ(r.record().state, kContraptionIdle);
    EXPECT_TRUE(r.loadAt(0));
}

TEST(Contraption, GantryRidesARailWhoseSegmentsFaceBothWays) {
    GantryRig r;
    for (int x = 1; x <= 6; x += 2) {
        r.plot->remove(r.plot->partAt({ x, 0, 0 }));
        ASSERT_GE(r.plot->place(RotationPlot_PartAt(PartType::GantryShaft, { x, 0, 0 }, RotationPlot_OrientFor({ -1, 0, 0 }))), 0);
    }
    ASSERT_TRUE(r.engage());
    for (int tick = 1; tick <= 200; ++tick) {
        r.run(1);
        ASSERT_EQ(r.record().progress, tick * 17) << "one way all the ride";
    }
    r.run(600);
    ASSERT_TRUE(r.loadAt(6));
    r.milli = -kRigSpeed;
    r.run(600);
    EXPECT_TRUE(r.loadAt(0));
}

TEST(Contraption, GantryWhosePlotIsEmptiedMidRideIsSavedAndLands) {
    GantryRig r;
    ASSERT_TRUE(r.engage());
    r.run(100);
    for (int x = 0; x <= 6; ++x) r.plot->remove(r.plot->partAt({ x, 0, 0 }));
    ASSERT_EQ(r.plot->partCount(), 0);
    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    Contraption_SaveBodies(f);
    r.body->plots->save(f, kBody);
    fflush(f);
    rewind(f);
    Contraption_Reset();
    r.world.objects.resize(1);
    char tok[64] = {};
    ASSERT_EQ(fscanf(f, " %63s", tok), 1);
    ASSERT_TRUE(Contraption_LoadBodyLine(tok, f));
    auto plots = std::make_unique<PlotSet>();
    ASSERT_TRUE(plots->load(f));
    fclose(f);
    r.body->plots = std::move(plots);
    r.plot = r.body->plots->byId(7u);
    ASSERT_NE(r.plot, nullptr) << "the record's plot is saved though nothing is left on it";
    r.plot->up = { 0, 1, 0 }; r.plot->east = { 1, 0, 0 }; r.plot->north = { 0, 0, 1 };
    Contraption_LoadDone(r.world);
    r.run(600);
    EXPECT_EQ(r.record().state, kContraptionIdle);
    EXPECT_TRUE(r.loadAt(2)) << "the nearest cell";
}

TEST(Contraption, AClientsCopyOfAGantryFollowsAndLandsAsTheHosts) {
    Hosting host;
    {
        GantryRig r;
        ASSERT_TRUE(r.engage());
        r.run(600);
        ASSERT_TRUE(r.loadAt(6));
    }
    ASSERT_EQ(host.sent.size(), 2u);
    GantryRig r;
    gNetRole = NetRole::Client;
    Contraption lift = host.sent[0].c;
    lift.rate = kRigSpeed;
    Contraption_ApplyNet(r.world, lift, false, std::move(host.sent[0].moving));
    r.run(30);
    EXPECT_EQ(r.record().progress, lift.progress + 30 * 17);
    r.run(600);
    EXPECT_EQ(r.record().progress, 6 * kContraptionUnit) << "a client never predicts past the rail";
    Contraption_ApplyNet(r.world, host.sent[1].c, true, nullptr);
    EXPECT_TRUE(r.loadAt(6));
    EXPECT_EQ(r.record().progress, 0);
}

TEST(Contraption, GantryShaftIsAShaftAndTheCarriageIsNotInTheRotationGraph) {
    RotationPartMsg m;
    ASSERT_TRUE(RotationPlot_Describe(RotationPlot_PartAt(PartType::GantryShaft, { 0, 0, 0 }, RotationPlot_OrientFor({ 1, 0, 0 })), 0, m));
    EXPECT_EQ(m.geom.axis, 0);
    EXPECT_FALSE(RotationPlot_Describe(RotationPlot_PartAt(PartType::GantryCarriage, { 0, 1, 0 }, 0), 1, m));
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
