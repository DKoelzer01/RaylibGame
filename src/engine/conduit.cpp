#include "conduit.h"
#include "utils/logger.h"

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <set>
#include <sstream>

// A run is a polyline of axis-aligned segments; a slot is owned by at most one run. The placement check only reads the
// occupancy and the runs it is given, so the game and the tests pass their own maps.

namespace {
std::string Trim(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && (s[a] == ' ' || s[a] == '\t' || s[a] == '\r')) ++a;
    while (b > a && (s[b - 1] == ' ' || s[b - 1] == '\t' || s[b - 1] == '\r')) --b;
    return s.substr(a, b - a);
}
std::vector<std::string> Split(const std::string& s, char c) {
    std::vector<std::string> out;
    size_t start = 0;
    for (size_t i = 0; i <= s.size(); ++i)
        if (i == s.size() || s[i] == c) { out.push_back(Trim(s.substr(start, i - start))); start = i + 1; }
    return out;
}
std::vector<std::string> Words(const std::string& s) {
    std::vector<std::string> w;
    std::istringstream is(s);
    std::string t;
    while (is >> t) w.push_back(t);
    return w;
}
std::string ReadFile(const char* path) {
    std::ifstream f(path);
    std::stringstream ss;
    ss << f.rdbuf();
    return ss.str();
}
bool ParseInt(const std::string& s, int& v) {
    if (s.empty()) return false;
    char* e = nullptr;
    const long r = strtol(s.c_str(), &e, 10);
    if (*e != 0) return false;
    v = (int)r;
    return true;
}

int Get(const CInt3& p, int a) { return a == 0 ? p.x : a == 1 ? p.y : p.z; }
void Set(CInt3& p, int a, int v) { (a == 0 ? p.x : a == 1 ? p.y : p.z) = v; }
CInt3 Add(CInt3 p, int a, int d) { Set(p, a, Get(p, a) + d); return p; }

// The axis a segment runs along, -1 when it is zero-length or diagonal.
int AxisOf(const CInt3& a, const CInt3& b) {
    int axis = -1, n = 0;
    for (int i = 0; i < 3; ++i) if (Get(a, i) != Get(b, i)) { axis = i; ++n; }
    return n == 1 ? axis : -1;
}

// The slots c + (da, db) on the two cross axes of `axis` around one centreline slot.
void AddBlock(CInt3 c, int axis, int size, std::vector<CInt3>& out) {
    const int ca = (axis + 1) % 3, cb = (axis + 2) % 3;
    const int lo = -(size / 2), hi = lo + size - 1;
    for (int da = lo; da <= hi; ++da)
        for (int db = lo; db <= hi; ++db) out.push_back(Add(Add(c, ca, da), cb, db));
}
// A belt's cross-section around one centreline slot: a horizontal segment kBeltWidth across and kBeltHeight up;
// a y segment (#3997) kBeltWidth x kBeltWidth in x and z at one y.
void AddBeltBlock(CInt3 c, int axis, std::vector<CInt3>& out) {
    const int lo = -(kBeltWidth / 2);
    if (axis == 1) {
        for (int d = lo; d < lo + kBeltWidth; ++d)
            for (int e = lo; e < lo + kBeltWidth; ++e) out.push_back(Add(Add(c, 0, d), 2, e));
        return;
    }
    const int cross = axis == 0 ? 2 : 0;
    for (int d = lo; d < lo + kBeltWidth; ++d)
        for (int h = 0; h < kBeltHeight; ++h) out.push_back(Add(Add(c, cross, d), 1, h));
}
void AddRunBlock(const ConduitRun& run, CInt3 c, int axis, std::vector<CInt3>& out) {
    if (run.kind == ConduitKind::Belt) AddBeltBlock(c, axis, out);
    else AddBlock(c, axis, run.size, out);
}
void SegSlots(const ConduitRun& run, const CInt3& a, const CInt3& b, int axis, std::vector<CInt3>& out) {
    const int dir = Get(b, axis) > Get(a, axis) ? 1 : -1;
    const int len = std::abs(Get(b, axis) - Get(a, axis));
    for (int t = 0; t <= len; ++t) AddRunBlock(run, Add(a, axis, dir * t), axis, out);
}

int FloorDiv8(int v) { return (v >= 0 ? v : v - 7) / 8; }

const char* const kKindNames[] = { "cable", "pipe", "belt", "tube", "fiber" };
bool ParseKind(const std::string& s, ConduitKind& k) {
    for (int i = 0; i < 5; ++i) if (s == kKindNames[i]) { k = (ConduitKind)i; return true; }
    return false;
}

const char* const kPortKinds[] = { "power_in", "power_out", "fluid_in", "fluid_out", "item_in", "item_out", "rotation" };
bool PortKindFits(ConduitKind run, ConduitPortKind port) {
    if (run == ConduitKind::Fiber) return false; // (#3815) storage-network cable: no existing port kind fits
    if (run == ConduitKind::Cable) return port == ConduitPortKind::PowerIn || port == ConduitPortKind::PowerOut;
    if (run == ConduitKind::Belt || run == ConduitKind::Tube) return port == ConduitPortKind::ItemIn || port == ConduitPortKind::ItemOut;
    return port == ConduitPortKind::FluidIn || port == ConduitPortKind::FluidOut;
}
} // namespace

CInt3 Conduit_CellOf(CInt3 slot) { return { FloorDiv8(slot.x), FloorDiv8(slot.y), FloorDiv8(slot.z) }; }

const ConduitMaterial* ConduitCatalog::find(const std::string& id) const {
    for (const ConduitMaterial& m : mats) if (m.id == id) return &m;
    return nullptr;
}

ConduitCatalog Conduit_ParseMaterials(const std::string& text, std::vector<std::string>* errors) {
    ConduitCatalog cat;
    std::istringstream in(text);
    std::string raw;
    int lineNo = 0;
    while (std::getline(in, raw)) {
        ++lineNo;
        const std::string line = Trim(raw);
        if (line.empty() || line[0] == '#') continue;
        auto err = [&](const std::string& msg) { if (errors) errors->push_back("line " + std::to_string(lineNo) + ": " + msg); };
        const std::vector<std::string> parts = Split(line, '|');
        const std::vector<std::string> head = Words(parts[0]);
        ConduitMaterial m;
        if (head.size() != 2 || !ParseKind(head[0], m.kind)) { err("expected 'cable <id>', 'pipe <id>', 'belt <id>', 'tube <id>' or 'fiber <id>'"); continue; }
        m.id = head[1];
        bool ok = true;
        for (size_t i = 1; i < parts.size() && ok; ++i) {
            const std::vector<std::string> kv = Words(parts[i]);
            int n = 0;
            if (kv.size() != 2) { err("expected '<key> <value>' in '" + parts[i] + "'"); ok = false; break; }
            if (kv[0] == "item") { m.item = kv[1]; continue; }
            if (!ParseInt(kv[1], n) || n < 0) { err("bad number in '" + parts[i] + "'"); ok = false; break; }
            if (kv[0] == "units") m.unitsPerItem = n;
            else if (kv[0] == "volts" && m.kind == ConduitKind::Cable) m.volts = n;
            else if (kv[0] == "flow" && m.kind == ConduitKind::Pipe) m.flow = n;
            else if (kv[0] == "maxtemp" && m.kind == ConduitKind::Pipe) m.maxTempC = n;
            else if (kv[0] == "speed" && (m.kind == ConduitKind::Belt || m.kind == ConduitKind::Tube)) m.speed = n;
            else { err("unknown field '" + kv[0] + "' for this kind"); ok = false; }
        }
        if (!ok) continue;
        if (m.item.empty()) { err("missing 'item'"); continue; }
        if ((m.kind == ConduitKind::Belt || m.kind == ConduitKind::Tube) && m.speed < 1) { err("a belt or a tube needs 'speed' of at least 1"); continue; }
        if (m.unitsPerItem < 1) { err("'units' must be at least 1"); continue; }
        if (cat.find(m.id)) { err("duplicate material '" + m.id + "'"); continue; }
        cat.mats.push_back(m);
    }
    return cat;
}

const ConduitCatalog& Conduit_Materials() {
    static const ConduitCatalog all = [] {
        std::vector<std::string> errors;
        ConduitCatalog c = Conduit_ParseMaterials(ReadFile("resources/data/conduits.txt"), &errors);
        for (const std::string& e : errors) LOG_WARN("Conduit", "%s\n", e.c_str());
        return c;
    }();
    return all;
}

// (#3587) Caps: a corrupt or hostile run must not make Conduit_Slots or the occupancy map allocate without bound.
constexpr int kMaxRunCoord = 1 << 20;     // slots: every coordinate within +/- 1048576
constexpr int64_t kMaxRunLength = 65536;  // slots: one run's total centreline length

bool Conduit_ValidRun(const ConduitRun& run, std::string* why) {
    auto fail = [&](const std::string& m) { if (why) *why = m; return false; };
    if (run.points.size() < 2) return fail("a run needs at least 2 points");
    if (run.size < 1 || run.size > 4) return fail("size must be 1..4");
    for (const CInt3& p : run.points) {
        if (p.x > kMaxRunCoord || p.x < -kMaxRunCoord || p.y > kMaxRunCoord || p.y < -kMaxRunCoord
            || p.z > kMaxRunCoord || p.z < -kMaxRunCoord) return fail("coordinate out of range");
    }
    int prevAxis = -1, prevDir = 0;
    int64_t len = 0;
    for (size_t i = 1; i < run.points.size(); ++i) {
        const int axis = AxisOf(run.points[i - 1], run.points[i]);
        if (axis < 0) return fail("segment " + std::to_string(i) + " is zero-length or diagonal");
        len += (int64_t)std::abs(Get(run.points[i], axis) - Get(run.points[i - 1], axis));
        if (len > kMaxRunLength) return fail("run length exceeds cap");
        const int dir = Get(run.points[i], axis) > Get(run.points[i - 1], axis) ? 1 : -1;
        if (axis == prevAxis && dir == -prevDir) return fail("segment " + std::to_string(i) + " reverses onto the previous one");
        prevAxis = axis;
        prevDir = dir;
    }
    if (run.kind == ConduitKind::Belt) {
        if (run.size != kBeltWidth) return fail("a belt's size must be " + std::to_string(kBeltWidth));
        for (const CInt3& p : run.points) {
            if (p.y - Conduit_CellOf(p).y * 8 != 0) return fail("a belt lies on a cell floor (y a multiple of 8)");
            if ((p.x & 1) || (p.z & 1)) return fail("a belt's points are on the quarter-cell grid (even x and z)");
        }
    }
    return true;
}

std::vector<CInt3> Conduit_Slots(const ConduitRun& run) {
    std::vector<CInt3> out;
    if (!Conduit_ValidRun(run, nullptr)) return out;
    for (size_t i = 1; i < run.points.size(); ++i)
        SegSlots(run, run.points[i - 1], run.points[i], AxisOf(run.points[i - 1], run.points[i]), out);
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
}

int64_t Conduit_Length(const ConduitRun& run) {
    int64_t len = 0;
    for (size_t i = 1; i < run.points.size(); ++i) {
        const CInt3& a = run.points[i - 1];
        const CInt3& b = run.points[i];
        len += (int64_t)std::abs(a.x - b.x) + std::abs(a.y - b.y) + std::abs(a.z - b.z);
    }
    return len;
}

int Conduit_Cost(const ConduitRun& run, const ConduitMaterial& mat) {
    const int64_t units = mat.unitsPerItem > 0 ? mat.unitsPerItem : 1;
    const bool byLength = run.kind == ConduitKind::Belt || run.kind == ConduitKind::Tube; // (#1695) a cell is an item
    const int64_t need = byLength ? Conduit_Length(run) : Conduit_Length(run) * run.size * run.size;
    return (int)((need + units - 1) / units);
}

// ---- occupancy ----

namespace {
int BitIndex(CInt3 slot) {
    const CInt3 c = Conduit_CellOf(slot);
    return (slot.x - c.x * 8) + 8 * ((slot.y - c.y * 8) + 8 * (slot.z - c.z * 8));
}
} // namespace

void ConduitOccupancy::add(const ConduitRun& run) {
    for (const CInt3& s : Conduit_Slots(run)) {
        std::array<uint64_t, 8>& m = mask[Conduit_CellOf(s)]; // value-initialised to zero on first use
        const int b = BitIndex(s);
        m[b >> 6] |= (uint64_t)1 << (b & 63);
        owner[s] = run.id;
    }
}

void ConduitOccupancy::remove(const ConduitRun& run) {
    for (const CInt3& s : Conduit_Slots(run)) {
        auto o = owner.find(s);
        if (o == owner.end() || o->second != run.id) continue;
        owner.erase(o);
        auto it = mask.find(Conduit_CellOf(s));
        if (it == mask.end()) continue;
        const int b = BitIndex(s);
        it->second[b >> 6] &= ~((uint64_t)1 << (b & 63));
        bool any = false;
        for (uint64_t w : it->second) if (w) any = true;
        if (!any) mask.erase(it);
    }
}

int ConduitOccupancy::ownerAt(CInt3 slot) const {
    auto it = owner.find(slot);
    return it == owner.end() ? 0 : it->second;
}
bool ConduitOccupancy::cellUsed(CInt3 cell) const { return mask.count(cell) != 0; }
size_t ConduitOccupancy::cellCount() const { return mask.size(); }

// ---- placement ----

bool Conduit_BeltEndAtPort(CInt3 end, CInt3 next, const ConduitPortAt& port, ConduitKind kind) {
    // The port's slot moved down to its cell's floor: belts enter a machine at floor level, under the face centre. Each
    // horizontal axis may be off by one slot (belt points are even): a face centre (u = 4) on N and E is the odd slot 3
    // (7 - u) across, and the E and S faces are the odd slot 7 along (#2051: the end is then slot 6, still in the cell).
    // (#2559) Across, any end whose whole belt width fits in the face's cell connects, not only the face centre: the belt
    // spans [c - 2, c + 1], so c is 2..6 within the cell.
    // (#3997) axis == faceAxis: a vertical end (axis 1) matches no side face's normal axis.
    const int axis = AxisOf(end, next);
    const int cross = axis == 0 ? 2 : 0;
    const CInt3 cell = Conduit_CellOf(port.slot);
    const int across = Get(end, cross) - Get(cell, cross) * 8;
    const int faceAxis = port.face % 2 == 1 ? 0 : 2; // (#3997) the face's normal axis: E and W faces take belts along x, N and S along z
    return port.face < 4 && axis == faceAxis
        && (end.y == cell.y * 8 || (kind == ConduitKind::Tube && end.y == cell.y * 8 + 1))
        && std::abs(Get(end, axis) - Get(port.slot, axis)) <= 1
        && Get(Conduit_CellOf(end), axis) == Get(cell, axis) && across >= 2 && across <= 6;
}

bool Conduit_PipeEndAtPort(CInt3 end, CInt3 next, int size, const ConduitPortAt& port) {
    // The face's normal axis: E and W faces (odd, below 4) take runs along x, N and S along z, U and D along y.
    const int normal = port.face >= 4 ? 1 : (port.face % 2 == 1 ? 0 : 2);
    if (port.face > 5 || size > port.maxSize || AxisOf(end, next) != normal) return false;
    if (Get(end, normal) != Get(port.slot, normal)) return false; // along the run: the port's own slot, as before
    const CInt3 cell = Conduit_CellOf(port.slot);
    const int lo = -(size / 2), hi = lo + size - 1; // the block AddBlock builds around the centreline slot
    for (int a = 0; a < 3; ++a) {
        if (a == normal) continue;
        const int base = Get(cell, a) * 8;
        if (Get(end, a) + lo < base || Get(end, a) + hi > base + 7) return false;
    }
    return true;
}

bool Conduit_EndAtPort(const ConduitRun& run, CInt3 end, CInt3 next, const ConduitPortAt& port) {
    if (!PortKindFits(run.kind, port.kind)) return false;
    // (#1695) a tube is the belt's replacement: it docks with the belt-end geometry, only a pipe takes the pipe end.
    return (run.kind == ConduitKind::Belt || run.kind == ConduitKind::Tube) ? Conduit_BeltEndAtPort(end, next, port, run.kind)
        : Conduit_PipeEndAtPort(end, next, run.size, port);
}

bool Conduit_EndAtPortRole(const ConduitRun& run, CInt3 end, CInt3 next, const ConduitPortAt& port, bool sink) {
    if (!Conduit_EndAtPort(run, end, next, port)) return false;
    if (!port.directed) return true;
    if (port.kind == ConduitPortKind::ItemIn) return sink;
    if (port.kind == ConduitPortKind::ItemOut) return !sink;
    return true;
}

bool Conduit_EndWrongSide(const ConduitRun& run, CInt3 end, CInt3 next, const ConduitPortAt& port, bool sink) {
    if (!port.directed || !Conduit_EndAtPort(run, end, next, port)) return false;
    if (port.kind == ConduitPortKind::ItemIn) return !sink;
    if (port.kind == ConduitPortKind::ItemOut) return sink;
    return false;
}

std::vector<ConduitJoint> Conduit_Joints(const std::vector<ConduitRun>& runs, const std::vector<ConduitPortAt>& ports) {
    std::vector<ConduitJoint> out;
    for (const ConduitRun& r : runs) {
        const size_t n = r.points.size();
        if (n < 2) continue;
        for (int e = 0; e < 2; ++e) {
            const CInt3 pt = e == 0 ? r.points[0] : r.points[n - 1];
            const CInt3 other = e == 0 ? r.points[1] : r.points[n - 2];
            for (size_t i = 0; i < ports.size(); ++i)
                if (Conduit_EndAtPortRole(r, pt, other, ports[i], e == 1)) { out.push_back({ r.id, e, (int)i, pt }); break; } // the first port, as Conduit_CheckPlace picks
        }
    }
    return out;
}

ConduitPlaceResult Conduit_CheckPlace(const ConduitRun& run, const ConduitOccupancy& occ, const std::map<int, ConduitRun>& runs,
                                      const std::function<bool(CInt3 cell)>& solidCell, const std::vector<ConduitPortAt>& ports) {
    ConduitPlaceResult res;
    if (!Conduit_ValidRun(run, &res.why)) return res;

    const bool belt = run.kind == ConduitKind::Belt;
    const bool tube = run.kind == ConduitKind::Tube;
    auto compatible = [&](int id) {
        auto it = runs.find(id);
        if (it == runs.end() || it->second.kind != run.kind) return false;
        return belt || it->second.material == run.material; // belts of any material join (merges)
    };

    // The two ends: the point, the axis of its segment, its cap (the size x size block at the end; a belt's reaches
    // kBeltWidth / 2 slots back along the run so an end on another belt's centreline covers that belt's near half).
    struct End { CInt3 pt; std::set<CInt3> cap, reach, low; int owner = 0; bool portOk = false; CInt3 portCell; };
    End ends[2];
    for (int e = 0; e < 2; ++e) {
        const size_t n = run.points.size();
        const CInt3 pt = e == 0 ? run.points[0] : run.points[n - 1];
        const CInt3 other = e == 0 ? run.points[1] : run.points[n - 2];
        const int axis = AxisOf(pt, other);
        std::vector<CInt3> cap;
        if (belt) {
            const int back = Get(other, axis) > Get(pt, axis) ? 1 : -1;
            // A belt spans [c - 2, c + 1] across its centreline c: arriving from the low side (back -1) an end on c overlaps
            // 3 slots of it, from the high side 2 (#2057: merges from -x and -z were always blocked).
            const int reach = kBeltWidth / 2 + (back < 0 ? 1 : 0);
            for (int t = 0; t < reach; ++t) AddBeltBlock(Add(pt, axis, back * t), axis, cap);
        } else {
            AddBlock(pt, axis, run.size, cap);
            // (#1695) a tube spans [c - 1, c]: from the low side an end overlaps one slot more, as a belt does (#2057).
            // Occupancy only: the solid test keeps the cap.
            if (tube && Get(other, axis) < Get(pt, axis)) {
                std::vector<CInt3> more;
                AddBlock(Add(pt, axis, -1), axis, run.size, more);
                ends[e].low.insert(more.begin(), more.end());
            }
        }
        ends[e].pt = pt;
        ends[e].cap.insert(cap.begin(), cap.end());
        ends[e].owner = occ.ownerAt(pt);
        if (ends[e].owner == run.id) ends[e].owner = 0;
        if (ends[e].owner != 0 && compatible(ends[e].owner)) res.joinsRuns.push_back(ends[e].owner);
        for (size_t i = 0; i < ports.size(); ++i) {
            const ConduitPortAt& p = ports[i];
            if (!Conduit_EndAtPort(run, pt, other, p)) continue;
            ends[e].portOk = true;
            ends[e].portCell = Conduit_CellOf(p.slot);
            res.portIdx.push_back((int)i);
            // (#1695) a tube leaving an E or S face starts 2 slots inside the machine's cell (the end is even), one more
            // than its cap: the next slot along the run is exempt from the solid test too, within the port's cell.
            if (tube) {
                std::vector<CInt3> next;
                AddBlock(Add(pt, axis, Get(other, axis) > Get(pt, axis) ? 1 : -1), axis, run.size, next);
                ends[e].reach.insert(next.begin(), next.end());
            }
            break;
        }
    }

    std::set<CInt3> blocked;
    int lowCellY = 0;
    if (belt) {
        lowCellY = Conduit_CellOf(run.points[0]).y;
        for (const CInt3& p : run.points) lowCellY = std::min(lowCellY, Conduit_CellOf(p).y);
    }
    for (const CInt3& s : Conduit_Slots(run)) {
        const int o = occ.ownerAt(s);
        if (o != 0 && o != run.id) {
            bool meets = false;
            for (const End& e : ends)
                // (#1695) a tube splits where several tubes share an end block, and a slot records one of them: an end on a
                // tube may overlap any compatible tube within its cap.
                if ((tube ? compatible(e.owner) : e.owner == o) && compatible(o) && (e.cap.count(s) || e.low.count(s))) meets = true;
            if (!meets) { blocked.insert(s); continue; }
        }
        const CInt3 cell = Conduit_CellOf(s);
        if (solidCell && solidCell(cell)) {
            bool exempt = false;
            for (const End& e : ends) if (e.portOk && (e.cap.count(s) || (e.reach.count(s) && cell == e.portCell))) exempt = true;
            // (#1695) a tube centred on a cell floor reaches one slot into the solid cell under
            // it (slots y -1,0 at y=0): its bottom slot grazes that cell's top layer.
            if (!exempt && tube && s.y == cell.y * 8 + 7) exempt = true;
            if (!exempt) blocked.insert(s);
        }
        // A belt lies on something: only the cell under its lowest cell's floor layer is solid (the ground or a part's top).
        if (belt && solidCell && cell.y == lowCellY && s.y == cell.y * 8 && !solidCell({ cell.x, cell.y - 1, cell.z })) {
            bool exempt = false;
            for (const End& e : ends) if (e.portOk && e.portCell == cell) exempt = true;
            if (!exempt) blocked.insert(s);
        }
    }

    std::sort(res.joinsRuns.begin(), res.joinsRuns.end());
    res.joinsRuns.erase(std::unique(res.joinsRuns.begin(), res.joinsRuns.end()), res.joinsRuns.end());
    std::sort(res.portIdx.begin(), res.portIdx.end());
    res.portIdx.erase(std::unique(res.portIdx.begin(), res.portIdx.end()), res.portIdx.end());
    res.blocked.assign(blocked.begin(), blocked.end());
    res.ok = res.blocked.empty();
    if (!res.ok) res.why = std::to_string(res.blocked.size()) + " slot(s) blocked";
    return res;
}

// ---- ports ----

bool Conduit_ParsePorts(const std::string& spec, std::vector<ConduitPortDef>& out, std::string* why) {
    auto fail = [&](const std::string& m) { if (why) *why = m; return false; };
    std::vector<ConduitPortDef> tmp;
    for (const std::string& tok : Words(spec)) {
        const std::vector<std::string> parts = Split(tok, ':');
        if (parts.size() < 2 || parts.size() > 3) return fail("bad port '" + tok + "'");
        ConduitPortDef d;
        const size_t f = std::string("NESWUD").find(parts[0].size() == 1 ? parts[0][0] : '?');
        if (f == std::string::npos) return fail("bad face in '" + tok + "'");
        d.face = (int)f;
        std::string kind = parts[1];
        const size_t at = kind.find('@');
        if (at != std::string::npos) {
            const std::vector<std::string> uv = Split(kind.substr(at + 1), ',');
            if (uv.size() != 2 || !ParseInt(uv[0], d.u) || !ParseInt(uv[1], d.v) || d.u < 0 || d.u > 7 || d.v < 0 || d.v > 7)
                return fail("bad u,v in '" + tok + "'");
            kind = kind.substr(0, at);
        }
        int k = -1;
        for (int i = 0; i < 7; ++i) if (kind == kPortKinds[i]) k = i;
        if (k < 0) return fail("unknown port kind in '" + tok + "'");
        d.kind = (ConduitPortKind)k;
        if (parts.size() == 3) {
            if (parts[2].compare(0, 3, "max") != 0 || !ParseInt(parts[2].substr(3), d.maxSize) || d.maxSize < 1 || d.maxSize > 4)
                return fail("bad max in '" + tok + "'");
        }
        tmp.push_back(d);
    }
    out = tmp;
    return true;
}

std::vector<ConduitPortDef> Conduit_DefaultPorts(bool eu, bool generator, bool fluid) {
    std::vector<ConduitPortDef> out;
    auto add = [&](int face, ConduitPortKind k) { ConduitPortDef d; d.face = face; d.kind = k; out.push_back(d); };
    if (eu) for (int f = 0; f < 6; ++f) add(f, ConduitPortKind::PowerIn);
    if (generator) for (int f = 0; f < 6; ++f) add(f, ConduitPortKind::PowerOut);
    if (fluid) {
        add(4, ConduitPortKind::FluidIn); add(0, ConduitPortKind::FluidIn); add(3, ConduitPortKind::FluidIn); // U, N, W
        add(5, ConduitPortKind::FluidOut); add(2, ConduitPortKind::FluidOut); add(1, ConduitPortKind::FluidOut); // D, S, E
    }
    return out;
}

std::vector<ConduitPortDef> Conduit_MachinePorts(bool powerIn, bool powerOut, bool fluidIn, bool fluidOut) {
    // What the machine accepts and gives, from its flags: every machine takes items on its side faces, and each of the
    // four flows adds its ports on all six faces. Face-centre ports (ConduitPortDef's u, v and maxSize defaults).
    std::vector<ConduitPortDef> out;
    auto add = [&](int face, ConduitPortKind k) { ConduitPortDef d; d.face = face; d.kind = k; out.push_back(d); };
    for (int f = 0; f < 4; ++f) add(f, ConduitPortKind::ItemIn); // N E S W
    if (powerIn) for (int f = 0; f < 6; ++f) add(f, ConduitPortKind::PowerIn);
    if (powerOut) for (int f = 0; f < 6; ++f) add(f, ConduitPortKind::PowerOut);
    if (fluidIn) for (int f = 0; f < 6; ++f) add(f, ConduitPortKind::FluidIn);
    if (fluidOut) for (int f = 0; f < 6; ++f) add(f, ConduitPortKind::FluidOut);
    return out;
}

std::vector<ConduitPortAt> Conduit_CellPorts(const std::vector<CInt3>& cells, const std::vector<ConduitPortDef>& declared, int facing, bool gated) {
    static const CInt3 kOut[6] = { { 0, 0, -1 }, { 1, 0, 0 }, { 0, 0, 1 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 } }; // N E S W U D
    std::vector<ConduitPortDef> defs = declared;
    if (defs.empty()) // the default until a machine declares its own: an item port on each side face
        for (int f = 0; f < 4; ++f) { ConduitPortDef d; d.face = f; d.kind = ConduitPortKind::ItemIn; defs.push_back(d); }
    std::set<CInt3> inPart(cells.begin(), cells.end());
    std::vector<ConduitPortAt> out;
    for (const CInt3& c : cells)
        for (int f = 0; f < 6; ++f) {
            if (inPart.count({ c.x + kOut[f].x, c.y + kOut[f].y, c.z + kOut[f].z })) continue; // an inner face
            for (const ConduitPortDef& d : defs) {
                if ((d.face < 4 ? ((d.face + ((facing % 4) + 4) % 4) % 4) : d.face) != f) continue; // the declared face, turned by facing
                ConduitPortAt p; p.slot = Conduit_PortSlot(c, facing, d); p.face = f; p.kind = d.kind; p.maxSize = d.maxSize; p.directed = gated;
                out.push_back(p);
            }
        }
    return out;
}

CInt3 Conduit_PortSlot(CInt3 partCell, int partFacing, const ConduitPortDef& port) {
    // Local slot (0..7 per axis) in the part's own frame, written out per face. u runs left to right and v bottom to top
    // seen from outside the face: N looks toward +z (its right is -x), S toward -z (right +x), E toward -x (right -z),
    // W toward +x (right +z). U and D: u = x, v = z.
    const int u = port.u, v = port.v;
    int x = 0, y = 0, z = 0;
    switch (port.face) {
        case 0: x = 7 - u; y = v; z = 0; break; // N (-z)
        case 1: x = 7; y = v; z = 7 - u; break; // E (+x)
        case 2: x = u; y = v; z = 7; break;     // S (+z)
        case 3: x = 0; y = v; z = u; break;     // W (-x)
        case 4: x = u; y = 7; z = v; break;     // U (+y)
        default: x = u; y = 0; z = v; break;    // D (-y)
    }
    // Rotate 90 degrees clockwise seen from above per facing step: relative N (-z) becomes E (+x): (x, z) -> (7 - z, x).
    for (int i = 0, n = ((partFacing % 4) + 4) % 4; i < n; ++i) {
        const int nx = 7 - z, nz = x;
        x = nx;
        z = nz;
    }
    return { partCell.x * 8 + x, partCell.y * 8 + y, partCell.z * 8 + z };
}

// ---- save text ----

std::string Conduit_SaveRuns(const std::vector<ConduitRun>& runs) {
    std::ostringstream os;
    for (const ConduitRun& r : runs) {
        os << "run " << r.id << ' ' << kKindNames[(int)r.kind] << ' ' << r.material << ' ' << r.size
           << ' ' << r.points.size();
        for (const CInt3& p : r.points) os << ' ' << p.x << ' ' << p.y << ' ' << p.z;
        if (r.kind == ConduitKind::Tube && !r.filter.empty()) { // (#1695) trailing, so older lines load unchanged
            os << " filter";
            for (size_t i = 0; i < r.filter.size() && i < (size_t)kTubeFilterMax; ++i) os << ' ' << r.filter[i];
        }
        os << '\n';
    }
    return os.str();
}

bool Conduit_LoadRuns(const std::string& text, std::vector<ConduitRun>& out, std::string* why) {
    std::vector<ConduitRun> tmp;
    std::istringstream in(text);
    std::string raw;
    int lineNo = 0;
    while (std::getline(in, raw)) {
        ++lineNo;
        const std::string line = Trim(raw);
        if (line.empty() || line[0] == '#') continue;
        auto fail = [&](const std::string& m) { if (why) *why = "line " + std::to_string(lineNo) + ": " + m; return false; };
        const std::vector<std::string> w = Words(line);
        ConduitRun r;
        int n = 0;
        if (w.size() < 6 || w[0] != "run") return fail("expected 'run <id> <kind> <material> <size> <n> ...'");
        if (!ParseInt(w[1], r.id)) return fail("bad id");
        if (!ParseKind(w[2], r.kind)) return fail("kind must be cable, pipe, belt, tube or fiber");
        r.material = w[3];
        if (!ParseInt(w[4], r.size)) return fail("bad size");
        if (!ParseInt(w[5], n) || n < 0) return fail("bad point count");
        const size_t end = 6 + (size_t)n * 3;
        if (r.kind == ConduitKind::Tube && w.size() > end + 1 && w.size() <= end + 1 + kTubeFilterMax && w[end] == "filter")
            r.filter.assign(w.begin() + (ptrdiff_t)end + 1, w.end());
        else if (w.size() != end) return fail("expected " + std::to_string(n) + " points");
        for (int i = 0; i < n; ++i) {
            CInt3 p;
            if (!ParseInt(w[6 + i * 3], p.x) || !ParseInt(w[7 + i * 3], p.y) || !ParseInt(w[8 + i * 3], p.z)) return fail("bad coordinate");
            if (p.x > kMaxRunCoord || p.x < -kMaxRunCoord || p.y > kMaxRunCoord || p.y < -kMaxRunCoord
                || p.z > kMaxRunCoord || p.z < -kMaxRunCoord) return fail("coordinate out of range");
            r.points.push_back(p);
        }
        int64_t len = 0;
        for (size_t i = 1; i < r.points.size(); ++i) {
            len += (int64_t)std::abs(r.points[i].x - r.points[i - 1].x)
                 + (int64_t)std::abs(r.points[i].y - r.points[i - 1].y)
                 + (int64_t)std::abs(r.points[i].z - r.points[i - 1].z);
            if (len > kMaxRunLength) return fail("run length exceeds cap");
        }
        tmp.push_back(r);
    }
    out = tmp;
    return true;
}

// ---- conversion ----

std::vector<ConduitRun> Conduit_FromCells(const std::vector<CInt3>& cellsIn, ConduitKind kind, const std::string& material, int firstId) {
    std::set<CInt3> cells(cellsIn.begin(), cellsIn.end());
    std::vector<ConduitRun> out;
    int id = firstId;
    auto centre = [](CInt3 c) { return CInt3{ c.x * 8 + 4, c.y * 8 + 4, c.z * 8 + 4 }; };
    for (int axis = 0; axis < 3; ++axis) {
        for (const CInt3& c : cells) { // std::set iterates sorted: deterministic
            if (cells.count(Add(c, axis, -1)) || !cells.count(Add(c, axis, 1))) continue; // not a chain start, or a lone cell on this axis
            CInt3 last = c;
            while (cells.count(Add(last, axis, 1))) last = Add(last, axis, 1);
            ConduitRun r;
            r.id = id++;
            r.kind = kind;
            r.material = material;
            r.size = 1;
            r.points = { centre(c), centre(last) };
            out.push_back(r);
        }
    }
    return out;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

namespace {
ConduitRun MakeRun(int id, ConduitKind kind, const std::string& mat, int size, std::vector<CInt3> pts) {
    ConduitRun r;
    r.id = id; r.kind = kind; r.material = mat; r.size = size; r.points = std::move(pts);
    return r;
}
ConduitRun Cable(int id, int size, std::vector<CInt3> pts) { return MakeRun(id, ConduitKind::Cable, "copper", size, std::move(pts)); }
ConduitRun Pipe(int id, int size, std::vector<CInt3> pts) { return MakeRun(id, ConduitKind::Pipe, "iron", size, std::move(pts)); }

// A little world: runs by id plus their occupancy.
struct Plot {
    std::map<int, ConduitRun> runs;
    ConduitOccupancy occ;
    void put(const ConduitRun& r) { runs[r.id] = r; occ.add(r); }
};
bool Has(const std::vector<CInt3>& v, CInt3 p) { return std::find(v.begin(), v.end(), p) != v.end(); }
const std::function<bool(CInt3)> kNoSolid = [](CInt3) { return false; };
} // namespace

TEST(Conduit, TheGameFileParses) {
    std::vector<std::string> errors;
    std::ifstream f("resources/data/conduits.txt");
    ASSERT_TRUE(f.good()) << "run from the repo root";
    std::stringstream ss;
    ss << f.rdbuf();
    const ConduitCatalog cat = Conduit_ParseMaterials(ss.str(), &errors);
    for (const std::string& e : errors) ADD_FAILURE() << e;
    ASSERT_NE(cat.find("copper"), nullptr);
    EXPECT_EQ(cat.find("copper")->kind, ConduitKind::Cable);
    EXPECT_EQ(cat.find("copper")->volts, 32);
    ASSERT_NE(cat.find("iron"), nullptr);
    EXPECT_EQ(cat.find("iron")->kind, ConduitKind::Pipe);
    EXPECT_EQ(cat.find("iron")->flow, 40);
    EXPECT_EQ(cat.find("iron")->maxTempC, 250);
    EXPECT_EQ(cat.find("iron")->item, "pipe");
    ASSERT_NE(cat.find("tube"), nullptr) << "(#3812) the game file declares the tube material";
    EXPECT_TRUE(cat.find("tube")->kind == ConduitKind::Tube);
    EXPECT_EQ(cat.find("tube")->speed, 8); // (#1695) tubes outrun the fastest belt (6)
}

TEST(Conduit, ParseTubeMaterial) {
    std::vector<std::string> errors;
    ConduitCatalog cat = Conduit_ParseMaterials("tube t | item tube | units 8 | speed 4\n", &errors);
    EXPECT_TRUE(errors.empty());
    ASSERT_EQ(cat.mats.size(), 1u);
    EXPECT_TRUE(cat.mats[0].kind == ConduitKind::Tube);
    EXPECT_EQ(cat.mats[0].id, "t");
    EXPECT_EQ(cat.mats[0].item, "tube");
    EXPECT_EQ(cat.mats[0].unitsPerItem, 8);
    EXPECT_EQ(cat.mats[0].speed, 4);
    std::vector<std::string> e2;
    EXPECT_EQ(Conduit_ParseMaterials("tube t | item tube | units 8\n", &e2).mats.size(), 0u) << "a tube needs speed";
    std::vector<std::string> e4;
    EXPECT_EQ(Conduit_ParseMaterials("belt basic | item conveyor | units 8 | speed 6\ntube basic | item tube | units 8 | speed 4\n", &e4).mats.size(), 1u);
    EXPECT_EQ(e4.size(), 1u);
}

TEST(Conduit, BadMaterialLinesError) {
    std::vector<std::string> errors;
    const ConduitCatalog cat = Conduit_ParseMaterials(
        "cable a | item cable | units 8 | volts 32\n"
        "cable b | item cable | units eight\n"
        "wire c | item x\n"
        "pipe d | units 8\n"
        "cable a | item cable\n"
        "cable e | item cable | flow 4\n", &errors);
    EXPECT_EQ(cat.mats.size(), 1u);
    EXPECT_EQ(errors.size(), 5u);
    EXPECT_NE(errors[0].find("line 2"), std::string::npos);
}

TEST(Conduit, ValidRun) {
    std::string why;
    EXPECT_TRUE(Conduit_ValidRun(Cable(1, 1, { {0, 0, 0}, {5, 0, 0}, {5, 0, 4} }), &why)) << why;
    EXPECT_FALSE(Conduit_ValidRun(Cable(1, 1, { {0, 0, 0}, {3, 0, 3} }), &why));      // diagonal
    EXPECT_FALSE(Conduit_ValidRun(Cable(1, 1, { {0, 0, 0}, {0, 0, 0} }), &why));      // zero length
    EXPECT_FALSE(Conduit_ValidRun(Cable(1, 1, { {0, 0, 0} }), &why));                 // single point
    EXPECT_FALSE(Conduit_ValidRun(Cable(1, 0, { {0, 0, 0}, {3, 0, 0} }), &why));      // size 0
    EXPECT_FALSE(Conduit_ValidRun(Cable(1, 5, { {0, 0, 0}, {3, 0, 0} }), &why));      // size 5
    EXPECT_FALSE(Conduit_ValidRun(Cable(1, 1, { {0, 0, 0}, {5, 0, 0}, {2, 0, 0} }), &why)); // reversal
    EXPECT_TRUE(Conduit_ValidRun(Cable(1, 1, { {0, 0, 0}, {5, 0, 0}, {9, 0, 0} }), &why));  // collinear is fine
}

TEST(Conduit, ValidRunCaps) { // (#3587) the length and coordinate caps
    std::string why;
    EXPECT_TRUE(Conduit_ValidRun(Cable(1, 1, { {0, 0, 0}, {65536, 0, 0} }), &why)) << why;          // the length at the cap
    EXPECT_FALSE(Conduit_ValidRun(Cable(1, 1, { {0, 0, 0}, {65537, 0, 0} }), &why));               // one slot over
    EXPECT_TRUE(Conduit_ValidRun(Cable(1, 1, { {-1048576, 0, 0}, {-1048575, 0, 0} }), &why)) << why; // the coordinate at -kMaxRunCoord
    EXPECT_FALSE(Conduit_ValidRun(Cable(1, 1, { {-1048577, 0, 0}, {-1048576, 0, 0} }), &why));      // one slot past
}

TEST(Conduit, LoadRunCaps) { // (#3587) the load path rejects out-of-range coordinates before any slot is built
    std::vector<ConduitRun> back;
    std::string why;
    EXPECT_TRUE(Conduit_LoadRuns("run 1 cable copper 1 2 1048576 0 0 1048575 0 0\n", back, &why)) << why;
    EXPECT_FALSE(Conduit_LoadRuns("run 1 cable copper 1 2 -2000000000 0 0 -1999999999 0 0\n", back, &why));
    EXPECT_NE(why.find("coordinate out of range"), std::string::npos);
}

TEST(Conduit, LoadRunLengthCap) { // (#3587) the loader enforces the total length cap, exactly at it loads
    std::vector<ConduitRun> back;
    std::string why;
    EXPECT_TRUE(Conduit_LoadRuns("run 1 cable copper 1 2 0 0 0 65536 0 0\n", back, &why)) << why;
    EXPECT_EQ(back.size(), 1u);
    back.clear();
    back.push_back(ConduitRun{});
    EXPECT_FALSE(Conduit_LoadRuns("run 1 cable copper 1 2 0 0 0 65537 0 0\n", back, &why));
    EXPECT_EQ(why, "line 1: run length exceeds cap");
    EXPECT_EQ(back.size(), 1u); // out unchanged on refusal
    EXPECT_FALSE(Conduit_LoadRuns("run 1 cable copper 1 3 0 0 0 40000 0 0 70000 0 0\n", back, &why));
    EXPECT_EQ(why, "line 1: run length exceeds cap");
    EXPECT_TRUE(Conduit_LoadRuns("run 1 cable copper 1 2 0 0 0 3 0 3\n", back, &why)) << why; // diagonal, under cap
}

TEST(Conduit, Slots) {
    EXPECT_EQ(Conduit_Slots(Cable(1, 1, { {0, 0, 0}, {2, 0, 0} })).size(), 3u);
    EXPECT_EQ(Conduit_Slots(Cable(1, 2, { {0, 0, 0}, {2, 0, 0} })).size(), 12u);
    // an L of size 1: 4 + 3 segments sharing the corner slot
    const std::vector<CInt3> l = Conduit_Slots(Cable(1, 1, { {0, 0, 0}, {3, 0, 0}, {3, 0, 3} }));
    EXPECT_EQ(l.size(), 7u);
    EXPECT_TRUE(std::is_sorted(l.begin(), l.end()));
    // size 2 covers c and c-1 on the cross axes (lo = -1)
    const std::vector<CInt3> t = Conduit_Slots(Cable(1, 2, { {0, 5, 0}, {0, 5, 1} }));
    EXPECT_TRUE(Has(t, { -1, 4, 0 }));
    EXPECT_TRUE(Has(t, { 0, 5, 1 }));
    EXPECT_FALSE(Has(t, { 1, 5, 0 }));
    // negative slots land in the right cells
    EXPECT_EQ(Conduit_CellOf({ -1, -8, -9 }), (CInt3{ -1, -1, -2 }));
    EXPECT_EQ(Conduit_CellOf({ 7, 8, 0 }), (CInt3{ 0, 1, 0 }));
    ConduitOccupancy occ;
    occ.add(Cable(1, 1, { {-2, 0, 0}, {1, 0, 0} }));
    EXPECT_TRUE(occ.cellUsed({ -1, 0, 0 }));
    EXPECT_TRUE(occ.cellUsed({ 0, 0, 0 }));
    EXPECT_EQ(occ.ownerAt({ -1, 0, 0 }), 1);
}

TEST(Conduit, LengthAndCost) {
    const ConduitMaterial m = *Conduit_ParseMaterials("cable t | item cable | units 8 | volts 1\n", nullptr).find("t");
    EXPECT_EQ(Conduit_Length(Cable(1, 1, { {0, 0, 0}, {3, 0, 0}, {3, 4, 0} })), 7);
    EXPECT_EQ(Conduit_Cost(Cable(1, 1, { {0, 0, 0}, {16, 0, 0} }), m), 2);
    EXPECT_EQ(Conduit_Cost(Cable(1, 2, { {0, 0, 0}, {16, 0, 0} }), m), 8);
    EXPECT_EQ(Conduit_Cost(Cable(1, 1, { {0, 0, 0}, {1, 0, 0} }), m), 1);
}

TEST(Conduit, Occupancy) {
    ConduitOccupancy occ;
    EXPECT_EQ(occ.cellCount(), 0u);
    const ConduitRun a = Cable(1, 1, { {0, 0, 0}, {20, 0, 0} }); // cells 0..2
    const ConduitRun b = Cable(2, 2, { {0, 0, 4}, {3, 0, 4} });
    occ.add(a);
    occ.add(b);
    EXPECT_EQ(occ.ownerAt({ 5, 0, 0 }), 1);
    EXPECT_EQ(occ.ownerAt({ 5, 0, 1 }), 0);
    EXPECT_EQ(occ.ownerAt({ 3, 0, 4 }), 2);
    EXPECT_TRUE(occ.cellUsed({ 2, 0, 0 }));
    EXPECT_FALSE(occ.cellUsed({ 3, 0, 0 }));
    EXPECT_EQ(occ.cellCount(), 4u); // a: 3 cells; b (size 2, y -1..0) adds (0,-1,0)
    occ.remove(a);
    EXPECT_EQ(occ.ownerAt({ 5, 0, 0 }), 0);
    EXPECT_EQ(occ.ownerAt({ 3, 0, 4 }), 2);
    EXPECT_EQ(occ.cellCount(), 2u);
    occ.remove(b);
    EXPECT_EQ(occ.cellCount(), 0u);
    EXPECT_FALSE(occ.cellUsed({ 0, 0, 0 }));
}

TEST(Conduit, CheckPlace) {
    Plot plot;
    plot.put(Cable(1, 1, { {0, 0, 0}, {20, 0, 0} }));
    plot.put(Pipe(3, 1, { {0, 0, 10}, {20, 0, 10} }));
    auto check = [&](const ConduitRun& r, const std::function<bool(CInt3)>& solid = kNoSolid, const std::vector<ConduitPortAt>& ports = {}) {
        return Conduit_CheckPlace(r, plot.occ, plot.runs, solid, ports);
    };

    ConduitPlaceResult r = check(Cable(2, 1, { {0, 0, 5}, {10, 0, 5} }));
    EXPECT_TRUE(r.ok) << r.why;
    EXPECT_TRUE(r.joinsRuns.empty());

    r = check(Cable(2, 1, { {2, 0, 5}, {2, 0, 3}, {-5, 0, 3} }));
    EXPECT_TRUE(r.ok) << r.why;

    // along the existing run, ends outside: the middle overlaps
    r = check(Cable(2, 1, { {-5, 0, 0}, {30, 0, 0} }));
    EXPECT_FALSE(r.ok);
    EXPECT_TRUE(Has(r.blocked, { 5, 0, 0 }));

    // a T: the new run's end lands on the side of run 1
    r = check(Cable(2, 1, { {5, 0, 4}, {5, 0, 0} }));
    EXPECT_TRUE(r.ok) << r.why;
    ASSERT_EQ(r.joinsRuns.size(), 1u);
    EXPECT_EQ(r.joinsRuns[0], 1);

    // an end-to-end joint
    r = check(Cable(2, 1, { {20, 0, 0}, {20, 0, 6} }));
    EXPECT_TRUE(r.ok) << r.why;
    EXPECT_EQ(r.joinsRuns, std::vector<int>({ 1 }));

    // a cable end onto a pipe
    r = check(Cable(2, 1, { {5, 0, 14}, {5, 0, 10} }));
    EXPECT_FALSE(r.ok);
    EXPECT_TRUE(Has(r.blocked, { 5, 0, 10 }));
    EXPECT_TRUE(r.joinsRuns.empty());

    // crossing in the middle
    r = check(Cable(2, 1, { {5, 0, -4}, {5, 0, 4} }));
    EXPECT_FALSE(r.ok);
    EXPECT_TRUE(Has(r.blocked, { 5, 0, 0 }));

    // a corner on the run is a crossing, not a meeting
    r = check(Cable(2, 1, { {5, 0, 4}, {5, 0, 0}, {8, 0, 0} }));
    EXPECT_FALSE(r.ok);

    // into a solid cell
    const std::function<bool(CInt3)> solid = [](CInt3 c) { return c == CInt3{ 0, 0, 1 }; };
    r = check(Cable(2, 1, { {0, 0, 5}, {0, 0, 10} }), solid);
    EXPECT_FALSE(r.ok);
    EXPECT_TRUE(Has(r.blocked, { 0, 0, 8 }));
    EXPECT_FALSE(Has(r.blocked, { 0, 0, 7 }));

    // ending exactly at a fitting port slot in a solid cell (cell 3,0,0 is x 24..31)
    const std::function<bool(CInt3)> solid3 = [](CInt3 c) { return c == CInt3{ 3, 0, 0 }; };
    ConduitPortAt port; port.slot = { 24, 4, 4 }; port.face = 3; port.kind = ConduitPortKind::PowerIn; port.maxSize = 4;
    std::vector<ConduitPortAt> ports = { { { 99, 99, 99 }, 0, ConduitPortKind::PowerIn, 4 }, port };
    r = check(Cable(2, 1, { {10, 4, 4}, {24, 4, 4} }), solid3, ports);
    EXPECT_TRUE(r.ok) << r.why;
    EXPECT_EQ(r.portIdx, std::vector<int>({ 1 }));
    // one slot short of the port is not a connection and not inside the solid cell either: ok but no port
    r = check(Cable(2, 1, { {10, 4, 4}, {23, 4, 4} }), solid3, ports);
    EXPECT_TRUE(r.ok);
    EXPECT_TRUE(r.portIdx.empty());
    // size 2 into a port that takes 2: ok; into one that takes 1: blocked
    ports[1].maxSize = 2;
    r = check(Cable(2, 2, { {10, 4, 4}, {24, 4, 4} }), solid3, ports);
    EXPECT_TRUE(r.ok) << r.why;
    ports[1].maxSize = 1;
    r = check(Cable(2, 2, { {10, 4, 4}, {24, 4, 4} }), solid3, ports);
    EXPECT_FALSE(r.ok);
    EXPECT_TRUE(r.portIdx.empty());
    // a cable into a fluid port
    ports[1].maxSize = 4;
    ports[1].kind = ConduitPortKind::FluidIn;
    r = check(Cable(2, 1, { {10, 4, 4}, {24, 4, 4} }), solid3, ports);
    EXPECT_FALSE(r.ok);
    EXPECT_TRUE(Has(r.blocked, { 24, 4, 4 }));
    r = check(Pipe(4, 1, { {10, 4, 4}, {24, 4, 4} }), solid3, ports);
    EXPECT_TRUE(r.ok) << r.why;
    // an invalid run reports why
    r = check(Cable(2, 1, { {0, 0, 0} }));
    EXPECT_FALSE(r.ok);
    EXPECT_FALSE(r.why.empty());
}

TEST(Conduit, Ports) {
    std::vector<ConduitPortDef> p;
    std::string why;
    ASSERT_TRUE(Conduit_ParsePorts("N:power_in E:power_in S:fluid_out@2,6:max2", p, &why)) << why;
    ASSERT_EQ(p.size(), 3u);
    EXPECT_EQ(p[0].face, 0);
    EXPECT_EQ(p[0].kind, ConduitPortKind::PowerIn);
    EXPECT_EQ(p[0].u, 4);
    EXPECT_EQ(p[0].maxSize, 4);
    EXPECT_EQ(p[1].face, 1);
    EXPECT_EQ(p[2].face, 2);
    EXPECT_EQ(p[2].kind, ConduitPortKind::FluidOut);
    EXPECT_EQ(p[2].u, 2);
    EXPECT_EQ(p[2].v, 6);
    EXPECT_EQ(p[2].maxSize, 2);
    ASSERT_TRUE(Conduit_ParsePorts("U:rotation D:item_in@0,7 W:item_out:max1", p, &why)) << why;
    EXPECT_EQ(p.size(), 3u);
    EXPECT_EQ(p[1].v, 7);
    EXPECT_EQ(p[2].maxSize, 1);

    const char* bad[] = { "X:power_in", "N:steam", "N", "N:power_in@8,0", "N:power_in@1", "N:power_in:max5", "N:power_in:max0", "N:power_in:big2", "NN:power_in" };
    for (const char* b : bad) EXPECT_FALSE(Conduit_ParsePorts(b, p, &why)) << b;
    EXPECT_EQ(p.size(), 3u); // a failed parse leaves the output alone

    EXPECT_EQ(Conduit_DefaultPorts(true, false, false).size(), 6u);
    EXPECT_EQ(Conduit_DefaultPorts(false, true, false).size(), 6u);
    EXPECT_EQ(Conduit_DefaultPorts(false, false, true).size(), 6u);
    EXPECT_EQ(Conduit_DefaultPorts(true, false, true).size(), 12u);
    EXPECT_TRUE(Conduit_DefaultPorts(false, false, false).empty());
    int fluidIn = 0;
    for (const ConduitPortDef& d : Conduit_DefaultPorts(false, false, true)) if (d.kind == ConduitPortKind::FluidIn) { ++fluidIn; EXPECT_TRUE(d.face == 4 || d.face == 0 || d.face == 3); }
    EXPECT_EQ(fluidIn, 3);
}

TEST(Conduit, PortSlot) {
    const CInt3 cell{ 1, 2, -1 }; // slot origin (8, 16, -8)
    ConduitPortDef d;
    auto at = [&](int face, int facing, int u = 4, int v = 4) { d.face = face; d.u = u; d.v = v; return Conduit_PortSlot(cell, facing, d); };
    EXPECT_EQ(at(0, 0), (CInt3{ 11, 20, -8 }));  // N: z layer 0, x = 7 - u
    EXPECT_EQ(at(1, 0), (CInt3{ 15, 20, -5 }));  // E: x layer 7, z = 7 - u
    EXPECT_EQ(at(2, 0), (CInt3{ 12, 20, -1 }));  // S: z layer 7
    EXPECT_EQ(at(3, 0), (CInt3{ 8, 20, -4 }));   // W: x layer 0
    EXPECT_EQ(at(4, 0), (CInt3{ 12, 23, -4 }));  // U: y layer 7
    EXPECT_EQ(at(5, 0), (CInt3{ 12, 16, -4 }));  // D: y layer 0
    EXPECT_EQ(at(0, 0, 2, 6), (CInt3{ 13, 22, -8 }));
    EXPECT_EQ(at(0, 1), (CInt3{ 15, 20, -5 }));  // facing 1: relative N becomes E
    EXPECT_EQ(at(2, 1), (CInt3{ 8, 20, -4 }));   // relative S becomes W
    EXPECT_EQ(at(4, 1, 2, 6), (CInt3{ 9, 23, -6 })); // U rotates in its plane: local (2,7,6) -> (1,7,2)
    EXPECT_EQ(at(1, 4), at(1, 0));
}

TEST(Conduit, SaveLoad) {
    std::vector<ConduitRun> runs = { Cable(3, 2, { {0, 0, 0}, {5, 0, 0}, {5, -7, 0} }), Pipe(9, 1, { {-1, -2, -3}, {-1, -2, 4} }) };
    const std::string text = Conduit_SaveRuns(runs);
    EXPECT_EQ(text, "run 3 cable copper 2 3 0 0 0 5 0 0 5 -7 0\nrun 9 pipe iron 1 2 -1 -2 -3 -1 -2 4\n");
    std::vector<ConduitRun> back;
    std::string why;
    ASSERT_TRUE(Conduit_LoadRuns(text, back, &why)) << why;
    ASSERT_EQ(back.size(), 2u);
    for (size_t i = 0; i < 2; ++i) {
        EXPECT_EQ(back[i].id, runs[i].id);
        EXPECT_EQ(back[i].kind, runs[i].kind);
        EXPECT_EQ(back[i].material, runs[i].material);
        EXPECT_EQ(back[i].size, runs[i].size);
        EXPECT_TRUE(back[i].points == runs[i].points);
    }
    EXPECT_FALSE(Conduit_LoadRuns("run 1 cable copper 1 2 0 0 0 1 0 0\nrun 2 cable copper 1 2 0 0 0 1 0\n", back, &why));
    EXPECT_NE(why.find("line 2"), std::string::npos);
    EXPECT_FALSE(Conduit_LoadRuns("run 1 wire copper 1 2 0 0 0 1 0 0\n", back, &why));
    EXPECT_FALSE(Conduit_LoadRuns("run x cable copper 1 0\n", back, &why));
    EXPECT_FALSE(Conduit_LoadRuns("nonsense\n", back, &why));
}

TEST(Conduit, FromCells) {
    // an L of 5 cells: x chain (0..2, 0, 0) and z chain (2, 0, 0..2)
    const std::vector<ConduitRun> l = Conduit_FromCells({ {0, 0, 0}, {1, 0, 0}, {2, 0, 0}, {2, 0, 1}, {2, 0, 2} }, ConduitKind::Cable, "copper", 10);
    ASSERT_EQ(l.size(), 2u);
    EXPECT_EQ(l[0].id, 10);
    EXPECT_EQ(l[1].id, 11);
    EXPECT_TRUE((l[0].points == std::vector<CInt3>{ {4, 4, 4}, {20, 4, 4} }));
    EXPECT_TRUE((l[1].points == std::vector<CInt3>{ {20, 4, 4}, {20, 4, 20} }));
    EXPECT_EQ(l[0].size, 1);
    EXPECT_EQ(l[0].material, "copper");
    // they meet: the second run's end lies in the first run's slots
    ConduitOccupancy occ;
    occ.add(l[0]);
    EXPECT_EQ(occ.ownerAt(l[1].points[0]), 10);

    // a plus: both arms of x and z through the centre cell (1,0,1): two runs crossing at the shared centre slot
    const std::vector<CInt3> plus = { {1, 0, 1}, {0, 0, 1}, {2, 0, 1}, {1, 0, 0}, {1, 0, 2} };
    const std::vector<ConduitRun> p = Conduit_FromCells(plus, ConduitKind::Pipe, "iron", 1);
    ASSERT_EQ(p.size(), 2u);
    EXPECT_EQ(p[0].kind, ConduitKind::Pipe);
    EXPECT_TRUE((p[0].points == std::vector<CInt3>{ {4, 4, 12}, {20, 4, 12} }));
    EXPECT_TRUE((p[1].points == std::vector<CInt3>{ {12, 4, 4}, {12, 4, 20} }));
    const std::vector<CInt3> sa = Conduit_Slots(p[0]), sb = Conduit_Slots(p[1]);
    EXPECT_TRUE(Has(sa, { 12, 4, 12 }));
    EXPECT_TRUE(Has(sb, { 12, 4, 12 }));

    // an isolated cell gives nothing; a vertical pair gives one run along y
    EXPECT_TRUE(Conduit_FromCells({ {5, 5, 5} }, ConduitKind::Cable, "copper", 1).empty());
    const std::vector<ConduitRun> v = Conduit_FromCells({ {0, 1, 0}, {0, 0, 0}, {0, 1, 0} }, ConduitKind::Cable, "copper", 1);
    ASSERT_EQ(v.size(), 1u);
    EXPECT_TRUE((v[0].points == std::vector<CInt3>{ {4, 4, 4}, {4, 12, 4} }));
}

// ---- belts (#1735) ----
namespace {
ConduitRun Belt(int id, std::vector<CInt3> pts, const std::string& mat = "basic") { return MakeRun(id, ConduitKind::Belt, mat, kBeltWidth, std::move(pts)); }
const std::function<bool(CInt3)> kGround = [](CInt3 c) { return c.y < 0; }; // solid below y = 0
} // namespace

TEST(Conduit, BeltMaterialParses) {
    std::vector<std::string> errors;
    std::ifstream f("resources/data/conduits.txt");
    ASSERT_TRUE(f.good()) << "run from the repo root";
    std::stringstream ss;
    ss << f.rdbuf();
    const ConduitCatalog cat = Conduit_ParseMaterials(ss.str(), &errors);
    for (const std::string& e : errors) ADD_FAILURE() << e;
    ASSERT_NE(cat.find("basic"), nullptr);
    EXPECT_EQ(cat.find("basic")->kind, ConduitKind::Belt);
    EXPECT_EQ(cat.find("basic")->item, "conveyor");
    EXPECT_GT(cat.find("basic")->speed, 0);
    errors.clear();
    Conduit_ParseMaterials("belt a | item conveyor\nbelt b | item conveyor | speed 2 | volts 3\ncable c | item cable | speed 2\n", &errors);
    EXPECT_EQ(errors.size(), 3u); // no speed; volts on a belt; speed on a cable
}

TEST(Conduit, BeltValidAndSlots) {
    std::string why;
    EXPECT_TRUE(Conduit_ValidRun(Belt(1, { {2, 0, 4}, {20, 0, 4}, {20, 0, 30} }), &why)) << why;
    EXPECT_TRUE(Conduit_ValidRun(Belt(1, { {-6, -8, 4}, {-30, -8, 4} }), &why)) << why;
    EXPECT_TRUE(Conduit_ValidRun(Belt(1, { {2, 0, 4}, {2, 8, 4} }), &why)) << why;        // a vertical lift (#3997)
    EXPECT_FALSE(Conduit_ValidRun(Belt(1, { {2, 2, 4}, {20, 2, 4} }), &why));       // off the floor layer
    EXPECT_FALSE(Conduit_ValidRun(Belt(1, { {3, 0, 4}, {21, 0, 4} }), &why));       // odd x
    EXPECT_TRUE(Conduit_ValidRun(Belt(1, { {2, 0, 4}, {20, 0, 4}, {20, 8, 4}, {30, 8, 4} }), &why)) << why; // climbs
    EXPECT_FALSE(Conduit_ValidRun(Belt(1, { {2, 0, 4}, {10, 8, 4} }), &why));       // diagonal
    ConduitRun wide = Belt(1, { {2, 0, 4}, {20, 0, 4} });
    wide.size = 2;
    EXPECT_FALSE(Conduit_ValidRun(wide, &why));

    // along x at z 4: z 2..5 across, y 0..1 up
    const std::vector<CInt3> s = Conduit_Slots(Belt(1, { {0, 0, 4}, {8, 0, 4} }));
    EXPECT_EQ(s.size(), 9u * kBeltWidth * kBeltHeight);
    EXPECT_TRUE(Has(s, { 0, 0, 2 }));
    EXPECT_TRUE(Has(s, { 8, 1, 5 }));
    EXPECT_FALSE(Has(s, { 3, 2, 4 }));   // the 6 slots above stay free for conduits
    EXPECT_FALSE(Has(s, { 3, 0, 6 }));   // half a cell wide
    // along z: the cross axis is x
    const std::vector<CInt3> t = Conduit_Slots(Belt(1, { {4, 0, 0}, {4, 0, 2} }));
    EXPECT_TRUE(Has(t, { 2, 1, 2 }));
    EXPECT_FALSE(Has(t, { 4, 2, 0 }));
    // a cell holds two belts side by side
    ConduitOccupancy occ;
    occ.add(Belt(1, { {0, 0, 2}, {6, 0, 2} }));
    occ.add(Belt(2, { {0, 0, 6}, {6, 0, 6} }));
    EXPECT_EQ(occ.ownerAt({ 3, 0, 3 }), 1);
    EXPECT_EQ(occ.ownerAt({ 3, 0, 4 }), 2);
    EXPECT_EQ(occ.cellCount(), 1u);

    const ConduitMaterial m = *Conduit_ParseMaterials("belt t | item conveyor | units 8 | speed 6\n", nullptr).find("t");
    EXPECT_EQ(Conduit_Cost(Belt(1, { {0, 0, 4}, {16, 0, 4} }), m), 2); // one conveyor per cell of length, not per slot of area
    EXPECT_EQ(Conduit_Cost(Belt(1, { {0, 0, 4}, {2, 0, 4} }), m), 1);
}

TEST(Conduit, TubeCostsOneItemPerCellLikeABelt) { // (#1695)
    const ConduitMaterial m = *Conduit_ParseMaterials("tube t | item tube | units 8 | speed 4\n", nullptr).find("t");
    ConduitRun run = Belt(1, { {0, 0, 4}, {16, 0, 4} });
    run.kind = ConduitKind::Tube; run.size = 2;
    EXPECT_EQ(Conduit_Cost(run, m), 2);
    run.points = { {0, 0, 4}, {16, 0, 4}, {16, 0, 12} }; // a corner: 3 cells of length
    EXPECT_EQ(Conduit_Cost(run, m), 3);
    run.points = { {0, 0, 4}, {2, 0, 4} };
    EXPECT_EQ(Conduit_Cost(run, m), 1);
}

TEST(Conduit, BeltLift) {
    std::string why;
    EXPECT_TRUE(Conduit_ValidRun(Belt(1, { {0, 0, 4}, {0, 8, 4} }), &why)) << why;
    EXPECT_FALSE(Conduit_ValidRun(Belt(1, { {0, 0, 4}, {8, 8, 4} }), &why));   // diagonal
    // a y segment: 4x4 in x and z at one y, no height layer
    const std::vector<CInt3> s = Conduit_Slots(Belt(1, { {0, 0, 4}, {0, 8, 4} }));
    EXPECT_EQ(s.size(), 9u * kBeltWidth * kBeltWidth);
    EXPECT_TRUE(Has(s, { -2, 0, 2 }));
    EXPECT_TRUE(Has(s, { 1, 8, 5 }));
    EXPECT_FALSE(Has(s, { 0, 9, 4 }));
    // only the run's lowest cell needs a solid cell under it
    Plot plot;
    plot.put(Belt(1, { {0, 0, 4}, {0, 0, 20} }));
    EXPECT_TRUE(Conduit_CheckPlace(Belt(2, { {8, 0, 4}, {8, 8, 4}, {24, 8, 4} }), plot.occ, plot.runs, kGround, {}).ok);
    EXPECT_FALSE(Conduit_CheckPlace(Belt(3, { {8, 8, 12}, {8, 16, 12} }), plot.occ, plot.runs, kGround, {}).ok)
        << "a floating lift has no ground under its bottom cell";
}

TEST(Conduit, BeltPlace) {
    Plot plot;
    plot.put(Belt(1, { {0, 0, 4}, {30, 0, 4} }));
    auto check = [&](const ConduitRun& r, const std::function<bool(CInt3)>& solid = kGround, const std::vector<ConduitPortAt>& ports = {}) {
        return Conduit_CheckPlace(r, plot.occ, plot.runs, solid, ports);
    };

    // on the ground, clear: ok; in the air: every floor slot is blocked
    ConduitPlaceResult r = check(Belt(2, { {0, 0, 12}, {30, 0, 12} }));
    EXPECT_TRUE(r.ok) << r.why;
    r = check(Belt(2, { {0, 8, 12}, {30, 8, 12} }));
    EXPECT_FALSE(r.ok);
    EXPECT_TRUE(Has(r.blocked, { 5, 8, 12 }));
    EXPECT_FALSE(Has(r.blocked, { 5, 9, 12 })); // the open layer above needs nothing under it

    // a cable and a pipe run above the belt in the same cells
    plot.put(Cable(10, 1, { {0, 4, 4}, {30, 4, 4} }));
    r = check(Pipe(11, 2, { {0, 6, 2}, {30, 6, 2} }));
    EXPECT_TRUE(r.ok) << r.why;
    // ...but not in the open slot right above the belt, where items ride
    r = check(Cable(12, 1, { {0, 1, 4}, {30, 1, 4} }), kNoSolid);
    EXPECT_FALSE(r.ok);

    // a side belt ending on belt 1's centreline merges into it
    r = check(Belt(2, { {10, 0, 20}, {10, 0, 4} }));
    EXPECT_TRUE(r.ok) << r.why;
    EXPECT_EQ(r.joinsRuns, std::vector<int>({ 1 }));
    // of another material too
    r = check(Belt(2, { {10, 0, 20}, {10, 0, 4} }, "steel"));
    EXPECT_TRUE(r.ok) << r.why;
    // ending past the centreline crosses the far half: blocked
    r = check(Belt(2, { {10, 0, 20}, {10, 0, 2} }));
    EXPECT_FALSE(r.ok);
    // (#2057) from the other side (-z) too: belt 1 spans z 2..5, so this end overlaps 3 slots of it
    r = check(Belt(2, { {10, 0, -12}, {10, 0, 4} }));
    EXPECT_TRUE(r.ok) << r.why;
    EXPECT_EQ(r.joinsRuns, std::vector<int>({ 1 }));
    r = check(Belt(2, { {10, 0, -12}, {10, 0, 6} }));
    EXPECT_FALSE(r.ok) << "past the centreline from -z";
    // crossing through belt 1
    r = check(Belt(2, { {10, 0, 20}, {10, 0, -10} }));
    EXPECT_FALSE(r.ok);
    // end to end, continuing along x
    r = check(Belt(2, { {30, 0, 4}, {50, 0, 4} }));
    EXPECT_TRUE(r.ok) << r.why;
    EXPECT_EQ(r.joinsRuns, std::vector<int>({ 1 }));
    // a belt end onto a cable is no meeting
    r = check(Cable(13, 1, { {10, 1, 20}, {10, 1, 4} }), kNoSolid);
    EXPECT_FALSE(r.ok);
}

TEST(Conduit, BeltPorts) {
    Plot plot;
    // a machine in cell (5, 0, 0): slots x 40..47; its W face item_in at face centre (z = u = 4)
    const std::function<bool(CInt3)> solid = [](CInt3 c) { return c.y < 0 || c == CInt3{ 5, 0, 0 }; };
    ConduitPortDef def; def.face = 3; def.kind = ConduitPortKind::ItemIn;
    ConduitPortAt w; w.slot = Conduit_PortSlot({ 5, 0, 0 }, 0, def); w.face = 3; w.kind = ConduitPortKind::ItemIn;
    EXPECT_EQ(w.slot, (CInt3{ 40, 4, 4 }));
    // its N face item_out: x = 7 - u = 3, an odd slot
    def.face = 0; def.kind = ConduitPortKind::ItemOut;
    ConduitPortAt n; n.slot = Conduit_PortSlot({ 5, 0, 0 }, 0, def); n.face = 0; n.kind = ConduitPortKind::ItemOut;
    EXPECT_EQ(n.slot, (CInt3{ 43, 4, 0 }));
    ConduitPortAt power = w; power.kind = ConduitPortKind::PowerIn;
    const std::vector<ConduitPortAt> ports = { power, w, n };

    ConduitPlaceResult r = Conduit_CheckPlace(Belt(1, { {10, 0, 4}, {40, 0, 4} }), plot.occ, plot.runs, solid, ports);
    EXPECT_TRUE(r.ok) << r.why;
    EXPECT_EQ(r.portIdx, std::vector<int>({ 1 }));
    // the N port: the belt's centreline x 44 or 42 is within one slot of 43
    r = Conduit_CheckPlace(Belt(2, { {44, 0, 0}, {44, 0, -20} }), plot.occ, plot.runs, solid, ports);
    EXPECT_TRUE(r.ok) << r.why;
    EXPECT_EQ(r.portIdx, std::vector<int>({ 2 }));
    r = Conduit_CheckPlace(Belt(2, { {42, 0, 0}, {42, 0, -20} }), plot.occ, plot.runs, solid, ports);
    EXPECT_EQ(r.portIdx, std::vector<int>({ 2 }));
    // one slot short of the face: no port, and not into the machine either
    r = Conduit_CheckPlace(Belt(1, { {10, 0, 4}, {38, 0, 4} }), plot.occ, plot.runs, solid, ports);
    EXPECT_TRUE(r.ok);
    EXPECT_TRUE(r.portIdx.empty());
    // into the machine past its face: blocked
    r = Conduit_CheckPlace(Belt(1, { {10, 0, 4}, {42, 0, 4} }), plot.occ, plot.runs, solid, ports);
    EXPECT_FALSE(r.ok);
    // (#2559) anywhere across the face where the belt's width fits in the cell (z 2..6), not only the centre
    for (int z : { 2, 6 }) {
        r = Conduit_CheckPlace(Belt(1, { {10, 0, z}, {40, 0, z} }), plot.occ, plot.runs, solid, ports);
        EXPECT_TRUE(r.ok) << "z " << z << ": " << r.why;
        EXPECT_EQ(r.portIdx, std::vector<int>({ 1 })) << "z " << z;
    }
    // a belt half off the face (z 0 spans -2..1, z 8 spans 6..9) is no port: it runs into the machine
    for (int z : { 0, 8 }) {
        r = Conduit_CheckPlace(Belt(1, { {10, 0, z}, {40, 0, z} }), plot.occ, plot.runs, solid, ports);
        EXPECT_FALSE(r.ok) << "z " << z;
        EXPECT_TRUE(r.portIdx.empty()) << "z " << z;
    }
    // a belt never connects to a power port
    const std::vector<ConduitPortAt> onlyPower = { power };
    r = Conduit_CheckPlace(Belt(1, { {10, 0, 4}, {40, 0, 4} }), plot.occ, plot.runs, solid, onlyPower);
    EXPECT_FALSE(r.ok);
    EXPECT_TRUE(r.portIdx.empty());

    // (#2051) The E and S faces are the odd slot 7 along: a belt ends at slot 6, inside the cell.
    def.face = 1; def.kind = ConduitPortKind::ItemIn;
    ConduitPortAt e; e.slot = Conduit_PortSlot({ 5, 0, 0 }, 0, def); e.face = 1; e.kind = def.kind;
    EXPECT_EQ(e.slot, (CInt3{ 47, 4, 3 }));
    def.face = 2;
    ConduitPortAt s; s.slot = Conduit_PortSlot({ 5, 0, 0 }, 0, def); s.face = 2; s.kind = def.kind;
    EXPECT_EQ(s.slot, (CInt3{ 44, 4, 7 }));
    const std::vector<ConduitPortAt> es = { e, s };
    r = Conduit_CheckPlace(Belt(1, { {70, 0, 4}, {46, 0, 4} }), plot.occ, plot.runs, solid, es);
    EXPECT_TRUE(r.ok) << r.why;
    EXPECT_EQ(r.portIdx, std::vector<int>({ 0 }));
    r = Conduit_CheckPlace(Belt(1, { {44, 0, 30}, {44, 0, 6} }), plot.occ, plot.runs, solid, es);
    EXPECT_TRUE(r.ok) << r.why;
    EXPECT_EQ(r.portIdx, std::vector<int>({ 1 }));
    r = Conduit_CheckPlace(Belt(1, { {70, 0, 4}, {48, 0, 4} }), plot.occ, plot.runs, solid, es);
    EXPECT_TRUE(r.portIdx.empty()) << "slot 8 is the next cell: no port";
    r = Conduit_CheckPlace(Belt(1, { {70, 0, 4}, {44, 0, 4} }), plot.occ, plot.runs, solid, es);
    EXPECT_FALSE(r.ok) << "past the face, into the machine";
    // (#3997) A v=0 N-face port sits on the cell floor (slot 43, 0, 0); a descending vertical belt end one cell away in
    // z must not dock to it: axis 1 is no side face's normal axis.
    ConduitPortDef lowDef; lowDef.face = 0; lowDef.u = 4; lowDef.v = 0; lowDef.kind = ConduitPortKind::ItemIn;
    ConduitPortAt lowN; lowN.slot = Conduit_PortSlot({ 5, 0, 0 }, 0, lowDef); lowN.face = 0; lowN.kind = ConduitPortKind::ItemIn;
    EXPECT_EQ(lowN.slot, (CInt3{ 43, 0, 0 }));
    const std::vector<ConduitPortAt> lowPorts = { lowN };
    r = Conduit_CheckPlace(Belt(3, { {44, 8, -8}, {44, 0, -8} }), plot.occ, plot.runs, solid, lowPorts);
    EXPECT_TRUE(r.ok) << r.why;
    EXPECT_TRUE(r.portIdx.empty()) << "a vertical end never docks to a side face";
}

TEST(Conduit, PipePorts) {
    Plot plot;
    // a machine in cell (5, 0, 0): slots x 40..47; its E face fluid_in at the odd slot 7 along u (z = 3, #2051)
    const std::function<bool(CInt3)> solid = [](CInt3 c) { return c.y < 0 || c == CInt3{ 5, 0, 0 }; };
    ConduitPortDef def; def.face = 1; def.kind = ConduitPortKind::FluidIn;
    ConduitPortAt e; e.slot = Conduit_PortSlot({ 5, 0, 0 }, 0, def); e.face = 1; e.kind = ConduitPortKind::FluidIn;
    EXPECT_EQ(e.slot, (CInt3{ 47, 4, 3 }));
    const std::vector<ConduitPortAt> ports = { e };
    ConduitPlaceResult r;

    // the old exact case: a size-2 pipe running along x ending at the port's slot is ok
    r = Conduit_CheckPlace(Pipe(1, 2, { {70, 4, 3}, {47, 4, 3} }), plot.occ, plot.runs, solid, ports);
    EXPECT_TRUE(r.ok) << r.why;
    EXPECT_EQ(r.portIdx, std::vector<int>({ 0 }));

    // the same pipe with the end moved by +1 slot in z (still inside the cell) is ok
    r = Conduit_CheckPlace(Pipe(1, 2, { {70, 4, 4}, {47, 4, 4} }), plot.occ, plot.runs, solid, ports);
    EXPECT_TRUE(r.ok) << r.why;
    EXPECT_EQ(r.portIdx, std::vector<int>({ 0 }));

    // the same pipe with the end moved by +1 slot in y (still inside the cell) is ok
    r = Conduit_CheckPlace(Pipe(1, 2, { {70, 5, 3}, {47, 5, 3} }), plot.occ, plot.runs, solid, ports);
    EXPECT_TRUE(r.ok) << r.why;
    EXPECT_EQ(r.portIdx, std::vector<int>({ 0 }));

    // moved so its block leaves the cell (z = -1): it runs beside the machine, no port
    r = Conduit_CheckPlace(Pipe(1, 2, { {70, 4, -1}, {47, 4, -1} }), plot.occ, plot.runs, solid, ports);
    EXPECT_TRUE(r.ok) << r.why; // free space beside the machine: valid, but no port
    EXPECT_TRUE(r.portIdx.empty()) << "z = cell base - 1";

    // moved so its block leaves the cell (z = 8, past the cell top) is not ok
    r = Conduit_CheckPlace(Pipe(1, 2, { {70, 4, 8}, {47, 4, 8} }), plot.occ, plot.runs, solid, ports);
    EXPECT_FALSE(r.ok) << r.why;
    EXPECT_TRUE(r.portIdx.empty()) << "z = cell base + 8";

    // a pipe running along z (wrong axis for face 1) is not ok
    r = Conduit_CheckPlace(Pipe(1, 2, { {47, 4, 12}, {47, 4, 3} }), plot.occ, plot.runs, solid, ports);
    EXPECT_FALSE(r.ok) << r.why;
    EXPECT_TRUE(r.portIdx.empty()) << "wrong axis";

    // size 5 with maxSize 4 is not ok
    r = Conduit_CheckPlace(Pipe(1, 5, { {70, 4, 3}, {47, 4, 3} }), plot.occ, plot.runs, solid, ports);
    EXPECT_FALSE(r.ok) << r.why;
    EXPECT_TRUE(r.portIdx.empty()) << "size 5 > maxSize 4";

    // assert Conduit_CheckPlace reports a portIdx for the off-centre pipe end (moved by +1 slot in z)
    r = Conduit_CheckPlace(Pipe(1, 2, { {70, 4, 4}, {47, 4, 4} }), plot.occ, plot.runs, solid, ports);
    EXPECT_TRUE(r.ok) << r.why;
    EXPECT_EQ(r.portIdx, std::vector<int>({ 0 }));
}

// (#2559) Conduit_Joints: one joint per run end that meets a fitting port, off-centre ends included; none for a wrong kind.
TEST(Conduit, Joints) {
    ConduitPortDef def; def.face = 1; def.kind = ConduitPortKind::FluidIn;
    ConduitPortAt e; e.slot = Conduit_PortSlot({ 5, 0, 0 }, 0, def); e.face = 1; e.kind = ConduitPortKind::FluidIn;
    const std::vector<ConduitPortAt> ports = { e };
    // a pipe whose first point is off-centre on the face joins; its far end is free
    std::vector<ConduitJoint> j = Conduit_Joints({ Pipe(1, 2, { {47, 4, 4}, {70, 4, 4} }) }, ports);
    ASSERT_EQ(j.size(), 1u);
    EXPECT_EQ(j[0].runId, 1); EXPECT_EQ(j[0].end, 0); EXPECT_EQ(j[0].portIdx, 0);
    EXPECT_EQ(j[0].at, (CInt3{ 47, 4, 4 }));
    // the same ends in the other order report end 1
    j = Conduit_Joints({ Pipe(2, 2, { {70, 4, 4}, {47, 4, 4} }) }, ports);
    ASSERT_EQ(j.size(), 1u);
    EXPECT_EQ(j[0].end, 1);
    // a pipe beside the machine, a cable on a fluid port and a belt on a fluid port: none
    EXPECT_TRUE(Conduit_Joints({ Pipe(3, 2, { {70, 4, -1}, {47, 4, -1} }) }, ports).empty());
    EXPECT_TRUE(Conduit_Joints({ Cable(4, 1, { {70, 4, 3}, {47, 4, 3} }) }, ports).empty());
    EXPECT_TRUE(Conduit_Joints({ Belt(5, { {70, 0, 4}, {46, 0, 4} }) }, ports).empty());
}

// (#2559) A run placed against the ports a machine declares (Conduit_ParsePorts + Conduit_CellPorts): each kind finds
// its own port, and a kind that does not fit the face it meets is not placed.
TEST(Conduit, PlaceAgainstDeclaredPorts) {
    Plot plot;
    // a machine in cell (5, 0, 0) declaring one port per face: fluid on E (max size 2), power on U, items on W
    const std::function<bool(CInt3)> solid = [](CInt3 c) { return c.y < 0 || c == CInt3{ 5, 0, 0 }; };
    std::vector<ConduitPortDef> decl; std::string why;
    ASSERT_TRUE(Conduit_ParsePorts("E:fluid_in:max2 U:power_in W:item_in", decl, &why)) << why;
    const std::vector<ConduitPortAt> ports = Conduit_CellPorts({ { 5, 0, 0 } }, decl);
    ConduitPlaceResult r;

    // a size-2 pipe on the E face's fluid port: placed, and it joins that port
    r = Conduit_CheckPlace(Pipe(1, 2, { {70, 4, 4}, {47, 4, 4} }), plot.occ, plot.runs, solid, ports);
    EXPECT_TRUE(r.ok) << r.why;
    ASSERT_EQ(r.portIdx.size(), 1u) << r.why;
    EXPECT_EQ(ports[r.portIdx[0]].kind, ConduitPortKind::FluidIn) << r.why;

    // the same pipe one size too big for that port's max 2: not placed
    r = Conduit_CheckPlace(Pipe(1, 3, { {70, 4, 4}, {47, 4, 4} }), plot.occ, plot.runs, solid, ports);
    EXPECT_FALSE(r.ok) << r.why;

    // a cable on a fluid face: not placed
    r = Conduit_CheckPlace(Cable(1, 1, { {70, 4, 3}, {47, 4, 3} }), plot.occ, plot.runs, solid, ports);
    EXPECT_FALSE(r.ok) << r.why;

    // a cable down onto the U face's power port: placed, on face 4 (U)
    r = Conduit_CheckPlace(Cable(1, 1, { {44, 20, 4}, {44, 7, 4} }), plot.occ, plot.runs, solid, ports);
    EXPECT_TRUE(r.ok) << r.why;
    ASSERT_EQ(r.portIdx.size(), 1u) << r.why;
    EXPECT_EQ(ports[r.portIdx[0]].kind, ConduitPortKind::PowerIn) << r.why;
    EXPECT_EQ(ports[r.portIdx[0]].face, 4) << r.why;

    // a pipe into the W face, where the machine declares an item port: not placed
    r = Conduit_CheckPlace(Pipe(1, 1, { {20, 4, 4}, {40, 4, 4} }), plot.occ, plot.runs, solid, ports);
    EXPECT_FALSE(r.ok) << r.why;

    // a belt into the W face's item port: placed
    r = Conduit_CheckPlace(Belt(1, { {20, 0, 4}, {40, 0, 4} }), plot.occ, plot.runs, solid, ports);
    EXPECT_TRUE(r.ok) << r.why;
    ASSERT_EQ(r.portIdx.size(), 1u) << r.why;
    EXPECT_EQ(ports[r.portIdx[0]].kind, ConduitPortKind::ItemIn) << r.why;
}

// (#2559) Conduit_CellPorts: the default is an item_in on each outer side face; declared ports replace it, on outer faces only.
TEST(Conduit, CellPorts) {
    const std::vector<CInt3> two = { { 0, 0, 0 }, { 1, 0, 0 } }; // a 2x1 machine along x
    std::vector<ConduitPortAt> p = Conduit_CellPorts(two, {});
    EXPECT_EQ(p.size(), 6u) << "2 cells x 4 side faces - the 2 inner ones";
    for (const ConduitPortAt& a : p) { EXPECT_EQ(a.kind, ConduitPortKind::ItemIn); EXPECT_LT(a.face, 4); }
    std::vector<ConduitPortDef> decl;
    std::string why;
    ASSERT_TRUE(Conduit_ParsePorts("E:item_out U:fluid_in:max2", decl, &why)) << why;
    p = Conduit_CellPorts(two, decl);
    ASSERT_EQ(p.size(), 3u) << "U on both cells; E only on the cell at x = 1 (the other's E is inner)";
    EXPECT_EQ(p[0].face, 4); EXPECT_EQ(p[0].kind, ConduitPortKind::FluidIn); EXPECT_EQ(p[0].maxSize, 2);
    EXPECT_EQ(p[1].face, 1); EXPECT_EQ(p[1].kind, ConduitPortKind::ItemOut); EXPECT_EQ(Conduit_CellOf(p[1].slot), (CInt3{ 1, 0, 0 }));
    EXPECT_EQ(p[2].face, 4); EXPECT_EQ(Conduit_CellOf(p[2].slot), (CInt3{ 1, 0, 0 }));
    // the default slots equal what the belt rule used before: the E face of cell (5, 0, 0) is slot (47, 4, 3)
    const std::vector<ConduitPortAt> one = Conduit_CellPorts({ { 5, 0, 0 } }, {});
    ASSERT_EQ(one.size(), 4u);
    EXPECT_EQ(one[1].face, 1);
    EXPECT_EQ(one[1].slot, (CInt3{ 47, 4, 3 }));
}

// (#3064) Gated ports: a belt's last point sinks into an ItemIn port, its first point loads from an ItemOut port.
TEST(Conduit, ItemPortDirectionGated) {
    std::vector<ConduitPortDef> decl;
    std::string why;
    ASSERT_TRUE(Conduit_ParsePorts("W:item_in E:item_out", decl, &why)) << why;
    const std::vector<ConduitPortAt> gated = Conduit_CellPorts({{0, 0, 0}}, decl, 0, true);
    ASSERT_EQ(gated.size(), 2u);
    for (const ConduitPortAt& p : gated) EXPECT_TRUE(p.directed);
    EXPECT_EQ(gated[0].face, 1); EXPECT_EQ(gated[0].kind, ConduitPortKind::ItemOut); // face order N E S W
    EXPECT_EQ(gated[1].face, 3); EXPECT_EQ(gated[1].kind, ConduitPortKind::ItemIn);
    const std::vector<ConduitPortAt> ungated = Conduit_CellPorts({{0, 0, 0}}, decl, 0, false);
    ASSERT_EQ(ungated.size(), 2u);
    for (const ConduitPortAt& p : ungated) EXPECT_FALSE(p.directed);
    // Only one end reaches the cell: slot 0 is the W face (ItemIn), slot 6 the E face (ItemOut, slot 7).
    EXPECT_EQ(Conduit_Joints({ Belt(1, { {-8, 0, 4}, {0, 0, 4} }) }, gated).size(), 1u); // last point on W: sinks
    EXPECT_EQ(Conduit_Joints({ Belt(1, { {0, 0, 4}, {8, 0, 4} }) }, gated).size(), 0u);  // first point on W: loads, rejected
    EXPECT_EQ(Conduit_Joints({ Belt(1, { {6, 0, 4}, {16, 0, 4} }) }, gated).size(), 1u); // first point on E: loads
    EXPECT_EQ(Conduit_Joints({ Belt(1, { {-8, 0, 4}, {6, 0, 4} }) }, gated).size(), 0u); // last point on E: sinks, rejected
    EXPECT_EQ(Conduit_Joints({ Belt(1, { {-8, 0, 4}, {0, 0, 4} }) }, ungated).size(), 1u);
    EXPECT_EQ(Conduit_Joints({ Belt(1, { {0, 0, 4}, {8, 0, 4} }) }, ungated).size(), 1u);
    EXPECT_EQ(Conduit_Joints({ Belt(1, { {6, 0, 4}, {16, 0, 4} }) }, ungated).size(), 1u);
    EXPECT_EQ(Conduit_Joints({ Belt(1, { {-8, 0, 4}, {6, 0, 4} }) }, ungated).size(), 1u);
}

// (#3064) Conduit_EndWrongSide: docks but on the wrong side of a directed port; ungated ports never wrong.
TEST(Conduit, WrongSideEnd) {
    std::vector<ConduitPortDef> decl;
    std::string why;
    ASSERT_TRUE(Conduit_ParsePorts("W:item_in E:item_out", decl, &why)) << why;
    const std::vector<ConduitPortAt> gated = Conduit_CellPorts({{0, 0, 0}}, decl, 0, true);
    const std::vector<ConduitPortAt> ungated = Conduit_CellPorts({{0, 0, 0}}, decl, 0, false);
    auto byFace = [](const std::vector<ConduitPortAt>& ps, int face) {
        for (const ConduitPortAt& p : ps) if (p.face == face) return p;
        return ConduitPortAt{};
    };
    const ConduitRun firstW = Belt(1, { {0, 0, 4}, {8, 0, 4} });
    const ConduitRun lastW = Belt(1, { {-8, 0, 4}, {0, 0, 4} });
    const ConduitRun firstE = Belt(1, { {6, 0, 4}, {16, 0, 4} });
    const ConduitRun lastE = Belt(1, { {-8, 0, 4}, {6, 0, 4} });
    EXPECT_TRUE(Conduit_EndWrongSide(firstW, {0, 0, 4}, {8, 0, 4}, byFace(gated, 3), false)); // load end on W item_in
    EXPECT_FALSE(Conduit_EndWrongSide(lastW, {0, 0, 4}, {-8, 0, 4}, byFace(gated, 3), true)); // sink end on W item_in
    EXPECT_FALSE(Conduit_EndWrongSide(firstE, {6, 0, 4}, {16, 0, 4}, byFace(gated, 1), false)); // load end on E item_out
    EXPECT_TRUE(Conduit_EndWrongSide(lastE, {6, 0, 4}, {-8, 0, 4}, byFace(gated, 1), true)); // sink end on E item_out
    for (const ConduitRun& r : { firstW, lastW, firstE, lastE }) {
        EXPECT_FALSE(Conduit_EndWrongSide(r, r.points[0], r.points[1], byFace(ungated, 3), false));
        EXPECT_FALSE(Conduit_EndWrongSide(r, r.points.back(), r.points[r.points.size() - 2], byFace(ungated, 1), true));
    }
    EXPECT_FALSE(Conduit_EndWrongSide(firstW, {0, 0, 4}, {8, 0, 4}, byFace(gated, 1), false)); // no dock at all
}

// (#3064) Conduit_CellPorts with a facing: a port declared N sits on the E face at facing 1, its slot turned with it;
// the inner-face test uses the rotated face, and U stays U.
TEST(Conduit, CellPortsFacing) {
    std::vector<ConduitPortDef> decl;
    std::string why;
    ASSERT_TRUE(Conduit_ParsePorts("N:fluid_out", decl, &why)) << why;
    const std::vector<ConduitPortAt> p = Conduit_CellPorts({ { 5, 0, 0 } }, decl, 1);
    ASSERT_EQ(p.size(), 1u);
    EXPECT_EQ(p[0].face, 1);
    EXPECT_EQ(p[0].kind, ConduitPortKind::FluidOut);
    EXPECT_EQ(p[0].slot, Conduit_PortSlot({ 5, 0, 0 }, 1, decl[0]));
    EXPECT_NE(p[0].slot, Conduit_PortSlot({ 5, 0, 0 }, 0, decl[0]));
    // Two cells along x: at facing 1 the E face of the first cell is inner, so the port appears once, on the second cell.
    const std::vector<CInt3> two = { { 0, 0, 0 }, { 1, 0, 0 } };
    const std::vector<ConduitPortAt> q = Conduit_CellPorts(two, decl, 1);
    ASSERT_EQ(q.size(), 1u);
    EXPECT_EQ(q[0].face, 1);
    EXPECT_EQ(Conduit_CellOf(q[0].slot), (CInt3{ 1, 0, 0 }));
    // Facing 2 turns N to S, exposed on both cells; U stays U.
    const std::vector<ConduitPortAt> r = Conduit_CellPorts(two, decl, 2);
    ASSERT_EQ(r.size(), 2u);
    for (const ConduitPortAt& a : r) EXPECT_EQ(a.face, 2);
    ASSERT_TRUE(Conduit_ParsePorts("U:fluid_in N:fluid_out", decl, &why)) << why;
    const std::vector<ConduitPortAt> s = Conduit_CellPorts({ { 5, 0, 0 } }, decl, 1);
    ASSERT_EQ(s.size(), 2u);
    EXPECT_EQ(s[0].face, 1);
    EXPECT_EQ(s[1].face, 4);
}

// (#2559) Conduit_MachinePorts: item_in on the side faces plus the flagged flows on all six; the item ports stay the
// default's, and a cable, a belt and a pipe each find their own port among them.
TEST(Conduit, MachinePorts) {
    EXPECT_EQ(Conduit_MachinePorts(false, false, false, false).size(), 4u);
    EXPECT_EQ(Conduit_MachinePorts(true, false, false, false).size(), 10u);
    EXPECT_EQ(Conduit_MachinePorts(true, true, true, true).size(), 28u);
    // item ports first, on the four side faces, at the same slots as the default
    const std::vector<ConduitPortAt> a = Conduit_CellPorts({ { 5, 0, 0 } }, Conduit_MachinePorts(false, false, false, false));
    const std::vector<ConduitPortAt> b = Conduit_CellPorts({ { 5, 0, 0 } }, {});
    ASSERT_EQ(a.size(), b.size());
    for (size_t i = 0; i < a.size(); ++i) {
        EXPECT_EQ(a[i].slot, b[i].slot);
        EXPECT_EQ(a[i].face, b[i].face);
        EXPECT_EQ(a[i].kind, b[i].kind);
    }
    // a power machine: the cable meets its E port, the pipe its U one, the belt still meets an item port
    const std::vector<ConduitPortAt> P = Conduit_CellPorts({ { 5, 0, 0 } }, Conduit_MachinePorts(true, false, false, false));
    std::vector<ConduitJoint> j = Conduit_Joints({ Cable(1, 1, { {70, 4, 4}, {47, 4, 4} }) }, P);
    ASSERT_EQ(j.size(), 1u);
    EXPECT_EQ(P[j[0].portIdx].kind, ConduitPortKind::PowerIn);
    EXPECT_EQ(P[j[0].portIdx].face, 1);
    j = Conduit_Joints({ Cable(2, 1, { {44, 20, 4}, {44, 7, 4} }) }, P);
    ASSERT_EQ(j.size(), 1u);
    EXPECT_EQ(P[j[0].portIdx].kind, ConduitPortKind::PowerIn);
    EXPECT_EQ(P[j[0].portIdx].face, 4);
    j = Conduit_Joints({ Belt(3, { {70, 0, 4}, {46, 0, 4} }) }, P);
    ASSERT_EQ(j.size(), 1u);
    EXPECT_EQ(P[j[0].portIdx].kind, ConduitPortKind::ItemIn);
    // a pipe: no fluid port on this machine
    EXPECT_TRUE(Conduit_Joints({ Pipe(4, 1, { {70, 4, 4}, {47, 4, 4} }) }, P).empty());
}

TEST(Conduit, BeltSaveLoad) {
    const std::vector<ConduitRun> runs = { Belt(4, { {2, 0, 4}, {20, 0, 4}, {20, 0, 30} }), Cable(5, 1, { {0, 4, 4}, {9, 4, 4} }) };
    const std::string text = Conduit_SaveRuns(runs);
    EXPECT_EQ(text.substr(0, 25), "run 4 belt basic 4 3 2 0 ");
    std::vector<ConduitRun> back;
    std::string why;
    ASSERT_TRUE(Conduit_LoadRuns(text, back, &why)) << why;
    ASSERT_EQ(back.size(), 2u);
    EXPECT_EQ(back[0].kind, ConduitKind::Belt);
    EXPECT_TRUE(back[0].points == runs[0].points);
    EXPECT_EQ(back[1].kind, ConduitKind::Cable);
}

TEST(Conduit, ParseTubeKind) {
    ConduitKind k;
    EXPECT_TRUE(ParseKind("tube", k)); EXPECT_EQ((int)k, 3);
    EXPECT_TRUE(ParseKind("cable", k)); EXPECT_EQ((int)k, 0);
    EXPECT_TRUE(ParseKind("pipe", k)); EXPECT_EQ((int)k, 1);
    EXPECT_TRUE(ParseKind("belt", k)); EXPECT_EQ((int)k, 2);
    EXPECT_FALSE(ParseKind("Tube", k));
    EXPECT_FALSE(ParseKind("conduit", k));
    EXPECT_FALSE(ParseKind("", k));
}

TEST(Conduit, SaveLoadTubeRunRoundTrip) {
    const std::string text = "run 7 tube glass 2 2 0 0 0 0 0 24\n";
    std::vector<ConduitRun> back;
    std::string why;
    ASSERT_TRUE(Conduit_LoadRuns(text, back, &why)) << why;
    ASSERT_EQ(back.size(), 1u);
    EXPECT_EQ((int)back[0].kind, 3);
    EXPECT_EQ(back[0].material, "glass");
    EXPECT_EQ(back[0].size, 2);
    ASSERT_EQ(back[0].points.size(), 2u);
    EXPECT_EQ(back[0].points[0], (CInt3{ 0, 0, 0 }));
    EXPECT_EQ(back[0].points[1], (CInt3{ 0, 0, 24 }));
    EXPECT_EQ(Conduit_SaveRuns(back), text);
}

TEST(Conduit, FiberKind) {
    ConduitKind k;
    EXPECT_TRUE(ParseKind("fiber", k)); EXPECT_EQ((int)k, 4);
    EXPECT_FALSE(PortKindFits(ConduitKind::Fiber, ConduitPortKind::ItemIn));
    EXPECT_FALSE(PortKindFits(ConduitKind::Fiber, ConduitPortKind::ItemOut));
    EXPECT_FALSE(PortKindFits(ConduitKind::Fiber, ConduitPortKind::PowerIn));
    EXPECT_FALSE(PortKindFits(ConduitKind::Fiber, ConduitPortKind::FluidIn));
    std::vector<std::string> errors;
    std::ifstream f("resources/data/conduits.txt");
    ASSERT_TRUE(f.good()) << "run from the repo root";
    std::stringstream ss; ss << f.rdbuf();
    const ConduitCatalog cat = Conduit_ParseMaterials(ss.str(), &errors);
    for (const std::string& e : errors) ADD_FAILURE() << e;
    ASSERT_NE(cat.find("fiber"), nullptr);
    EXPECT_EQ(cat.find("fiber")->kind, ConduitKind::Fiber);
    EXPECT_EQ(cat.find("fiber")->item, "fiber");
    EXPECT_EQ(cat.find("fiber")->unitsPerItem, 8);
    const std::string text = "run 9 fiber fiber 1 2 0 0 0 16 0 0\n";
    std::vector<ConduitRun> back; std::string why;
    ASSERT_TRUE(Conduit_LoadRuns(text, back, &why)) << why;
    ASSERT_EQ(back.size(), 1u);
    EXPECT_EQ(back[0].kind, ConduitKind::Fiber);
    EXPECT_EQ(Conduit_SaveRuns(back), text);
}

TEST(Conduit, TubePortFitsLikeBelt) {
    const ConduitKind tube = (ConduitKind)3;
    EXPECT_TRUE(PortKindFits(tube, ConduitPortKind::ItemIn));
    EXPECT_TRUE(PortKindFits(tube, ConduitPortKind::ItemOut));
    EXPECT_FALSE(PortKindFits(tube, ConduitPortKind::PowerIn));
    EXPECT_FALSE(PortKindFits(tube, ConduitPortKind::FluidIn));
    EXPECT_TRUE(PortKindFits(ConduitKind::Belt, ConduitPortKind::ItemIn));
}

TEST(Conduit, TubeFloorPlaceOnSolidGround) {
    // (#1695) a tube centred at y=0 reaches slots y -1,0; the y=-1 slot lies in the solid ground cell
    Plot plot;
    const ConduitRun tube = MakeRun(1, ConduitKind::Tube, "tube", 2, { {0, 0, 4}, {24, 0, 4} });
    const ConduitPlaceResult rTube = Conduit_CheckPlace(tube, plot.occ, plot.runs, kGround, {});
    EXPECT_TRUE(rTube.ok) << rTube.why;
    const ConduitRun pipe = Pipe(1, 2, { {0, 0, 4}, {24, 0, 4} });
    const ConduitPlaceResult rPipe = Conduit_CheckPlace(pipe, plot.occ, plot.runs, kGround, {});
    EXPECT_FALSE(rPipe.ok) << "the floor exemption is tube-only";
    EXPECT_TRUE(Has(rPipe.blocked, { 5, -1, 3 }));
}

TEST(Conduit, ATubeLeavesAndEntersAMachinesFaces) { // (#1695) the machine cell (0, 0, 0) is solid, over solid ground
    Plot plot;
    const auto solid = [](CInt3 c) { return c.y < 0 || c == CInt3{ 0, 0, 0 } || c == CInt3{ 5, 0, 0 }; };
    ConduitPortDef east; east.face = 1; east.kind = ConduitPortKind::ItemOut;
    ConduitPortDef west; west.face = 3; west.kind = ConduitPortKind::ItemIn;
    ConduitPortAt a; a.slot = Conduit_PortSlot({ 0, 0, 0 }, 0, east); a.face = 1; a.kind = east.kind;
    ConduitPortAt b; b.slot = Conduit_PortSlot({ 5, 0, 0 }, 0, west); b.face = 3; b.kind = west.kind;
    const ConduitRun out = MakeRun(1, ConduitKind::Tube, "tube", 2, { {6, 0, 4}, {40, 0, 4} });
    ConduitPlaceResult r = Conduit_CheckPlace(out, plot.occ, plot.runs, solid, { a, b });
    EXPECT_TRUE(r.ok) << r.why;
    r = Conduit_CheckPlace(MakeRun(2, ConduitKind::Tube, "tube", 2, { {40, 0, 4}, {6, 0, 4} }), plot.occ, plot.runs, solid, { a, b });
    EXPECT_TRUE(r.ok) << r.why;
    r = Conduit_CheckPlace(MakeRun(3, ConduitKind::Tube, "tube", 2, { {4, 0, 4}, {40, 0, 4} }), plot.occ, plot.runs, solid, { a, b });
    EXPECT_FALSE(r.ok) << "deeper in the machine is not its port";
}

TEST(Conduit, ATubeSplitsIntoTwoBranches) { // (#1695) a trunk, then two tubes from its end
    Plot plot;
    plot.put(MakeRun(1, ConduitKind::Tube, "tube", 2, { {0, 0, 4}, {32, 0, 4} }));
    plot.put(MakeRun(2, ConduitKind::Tube, "tube", 2, { {32, 0, 4}, {64, 0, 4} }));
    const ConduitRun side = MakeRun(3, ConduitKind::Tube, "tube", 2, { {32, 0, 4}, {32, 0, 44} });
    const ConduitPlaceResult r = Conduit_CheckPlace(side, plot.occ, plot.runs, kGround, {});
    EXPECT_TRUE(r.ok) << r.why;
    EXPECT_FALSE(Conduit_CheckPlace(MakeRun(4, ConduitKind::Tube, "tube", 2, { {32, 0, 4}, {8, 0, 4} }), plot.occ, plot.runs, kGround, {}).ok)
        << "back along the trunk is still blocked";
    // a tube spans [c - 1, c]: a branch toward -z overlaps one slot more of the x trunk than one toward +z
    const ConduitRun low = MakeRun(5, ConduitKind::Tube, "tube", 2, { {32, 0, 4}, {32, 0, -36} });
    const ConduitPlaceResult rz = Conduit_CheckPlace(low, plot.occ, plot.runs, kGround, {});
    EXPECT_TRUE(rz.ok) << "-z from an x trunk: " << rz.why;
    EXPECT_FALSE(Conduit_CheckPlace(MakeRun(6, ConduitKind::Tube, "tube", 2, { {32, 0, 5}, {32, 0, -36} }), plot.occ, plot.runs, kGround, {}).ok)
        << "past the centreline from -z";
    // and toward -x of a z trunk
    Plot along;
    along.put(MakeRun(1, ConduitKind::Tube, "tube", 2, { {4, 0, 0}, {4, 0, 32} }));
    along.put(MakeRun(2, ConduitKind::Tube, "tube", 2, { {4, 0, 32}, {4, 0, 64} }));
    const ConduitRun west = MakeRun(3, ConduitKind::Tube, "tube", 2, { {4, 0, 32}, {-36, 0, 32} });
    const ConduitPlaceResult rx = Conduit_CheckPlace(west, along.occ, along.runs, kGround, {});
    EXPECT_TRUE(rx.ok) << "-x from a z trunk: " << rx.why;
}

TEST(Conduit, ATubeEndDocksUnderTheBeltGeometry) { // (#1695)
    // the W-face item port of a machine in cell (5, 0, 0) at its face centre, as in BeltPorts: slot (40, 4, 4)
    ConduitPortDef def; def.face = 3; def.kind = ConduitPortKind::ItemIn;
    ConduitPortAt w; w.slot = Conduit_PortSlot({ 5, 0, 0 }, 0, def); w.face = 3; w.kind = ConduitPortKind::ItemIn;
    ASSERT_EQ(w.slot, (CInt3{ 40, 4, 4 }));
    const std::vector<CInt3> pts = { { 10, 0, 4 }, { 40, 0, 4 } };
    ConduitRun tube; tube.id = 1; tube.kind = ConduitKind::Tube; tube.material = "tube"; tube.size = 2; tube.points = pts;
    ConduitRun belt = tube; belt.kind = ConduitKind::Belt; belt.size = kBeltWidth;
    EXPECT_TRUE(Conduit_EndAtPort(belt, pts[1], pts[0], w)) << "the belt end docks";
    EXPECT_TRUE(Conduit_EndAtPort(tube, pts[1], pts[0], w)) << "#1695: a floor-level tube end docks like a belt end";
}
TEST(Conduit, TubeEndDocksOneSlotAboveTheFloorLayer) { // (#5387) a raised tube end (y = cell.y*8 + 1) docks; a belt at that height does not
    ConduitPortDef def; def.face = 3; def.kind = ConduitPortKind::ItemIn;
    ConduitPortAt w; w.slot = Conduit_PortSlot({ 5, 0, 0 }, 0, def); w.face = 3; w.kind = ConduitPortKind::ItemIn;
    ConduitRun tube; tube.id = 1; tube.kind = ConduitKind::Tube; tube.material = "tube"; tube.size = 2;
    tube.points = { { 10, 1, 4 }, { 40, 1, 4 } };
    ConduitRun belt = tube; belt.kind = ConduitKind::Belt; belt.size = kBeltWidth;
    EXPECT_TRUE(Conduit_EndAtPort(tube, tube.points[1], tube.points[0], w)) << "the tube end one slot above the floor layer docks";
    EXPECT_FALSE(Conduit_EndAtPort(belt, tube.points[1], tube.points[0], w)) << "a belt only docks at floor level";
    tube.points = { { 10, 2, 4 }, { 40, 2, 4 } };
    EXPECT_FALSE(Conduit_EndAtPort(tube, tube.points[1], tube.points[0], w)) << "two slots up is past the port";
}
TEST(Conduit, ATubeRunsFilterIsATrailingFieldOnItsSaveLine) { // (#1695)
    std::vector<ConduitRun> back;
    std::string why;
    ASSERT_TRUE(Conduit_LoadRuns("run 1 tube tube 2 2 0 0 0 8 0 0\n", back, &why)) << why;
    EXPECT_TRUE(back[0].filter.empty()) << "an older line has none";
    back[0].filter = { "stone", "iron_ingot" };
    const std::string text = Conduit_SaveRuns(back);
    EXPECT_EQ(text, "run 1 tube tube 2 2 0 0 0 8 0 0 filter stone iron_ingot\n");
    std::vector<ConduitRun> again;
    ASSERT_TRUE(Conduit_LoadRuns(text, again, &why)) << why;
    EXPECT_EQ(again[0].filter, back[0].filter);
    EXPECT_FALSE(Conduit_LoadRuns("run 1 belt basic 4 2 0 0 0 8 0 0 filter stone\n", again, &why)) << "tubes only";
    EXPECT_FALSE(Conduit_LoadRuns("run 1 tube tube 2 2 0 0 0 8 0 0 filter\n", again, &why));
}

#endif
