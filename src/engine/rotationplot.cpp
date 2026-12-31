#include "rotationplot.h"
#include <algorithm>
#include <set>
#include <tuple>

// Rotation on a plot (#1269). See rotationplot.h.

using Rotation::Cell; using Rotation::Node; using Rotation::NodeKind; using Rotation::Status; using Rotation::NetResult; using Rotation::Result;
using Rotation::MakeShaft; using Rotation::MakeCog; using Rotation::MakeGearbox; using Rotation::MakeSource; using Rotation::MakeConsumer;
using Rotation::FaceOf; using Rotation::Neighbour; using Rotation::BuildPartGraph; using Rotation::kHandCrank; using Rotation::kMillstone; using Rotation::kSaw; using Rotation::kPress;

Rotation::ConsumerSpec RotationPlot_Consumer(PartType t) {
    switch (t) {
    case PartType::Millstone: return kMillstone;
    case PartType::Saw: return kSaw;
    case PartType::Press: case PartType::Lathe: case PartType::Wiremill: case PartType::TripHammer: return kPress; // (#1614, #1734: as the press)
    case PartType::Mixer: return Rotation::kMixer; // (#1734)
    case PartType::RotarySieve: return Rotation::kSaw; // (#1734: 4 SU/RPM, 16 RPM, rated 32, as the saw)
    case PartType::RotaryPump: return Rotation::kMechPump; // (#1734: 4 SU/RPM, 8 RPM, rated 32)
    case PartType::BoreholeRig: return kPress; // (#2071: heavy work as the press, 8 SU/RPM; 1 unit per 4 s at its rated 32 RPM)
    case PartType::Bearing: return Rotation::kBearing; // (#3839)
    case PartType::Piston: return Rotation::kPiston; // (#5665)
    case PartType::Dynamo: return Rotation::kDynamo; // (#1271 L3)
    case PartType::Alternator: return Rotation::kAlternator; // (#5966)
    case PartType::SteamLab: return Rotation::kSteamLab; // (#1271 L6)
    case PartType::Bellows: return Rotation::kBellows; // (#1271 L2)
    case PartType::SteamAssembler: return Rotation::kSteamAssembler; // (#1271 L6b-2)
    default: return { 0, 0, 0 };
    }
}

int RotationPlot_OrientFor(Int3 to) {
    for (int i = 0; i < 24; ++i) { const int* M = Orientation(i); if (M[2] == to.x && M[5] == to.y && M[8] == to.z) return i; }
    return 0;
}

Part RotationPlot_PartAt(PartType t, Int3 cell, int orient) {
    Part p{ t, { 0, 0, 0 }, (uint8_t)orient };
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(p, fp);
    Int3 lo = fp.empty() ? Int3{ 0, 0, 0 } : fp[0].first;
    for (const auto& c : fp) lo = { std::min(lo.x, c.first.x), std::min(lo.y, c.first.y), std::min(lo.z, c.first.z) };
    p.origin = { cell.x - lo.x, cell.y - lo.y, cell.z - lo.z };
    return p;
}

bool RotationPlot_Describe(const Part& part, int partIndex, RotationPartMsg& out) {
    if (part.type == PartType::GantryCarriage) return false; // (#3839) it rides a rail and has no shaft port of its own
    if (!IsRotationPart(part.type) && !IsContraptionDrive(part.type)) return false;
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(part, fp);
    if (fp.empty()) return false;
    std::vector<Cell> cells;
    for (const auto& c : fp) cells.push_back({ c.first.x, c.first.y, c.first.z });
    // The local axis, turned by the part's orientation (row-major 3x3).
    const Int3 local = (part.type == PartType::Millstone || part.type == PartType::SteamLab || part.type == PartType::SteamAssembler) ? Int3{ 0, 1, 0 } : (part.type == PartType::Saw || part.type == PartType::Press || part.type == PartType::Lathe || part.type == PartType::Wiremill || part.type == PartType::TripHammer || part.type == PartType::Mixer || part.type == PartType::RotarySieve || part.type == PartType::RotaryPump || part.type == PartType::BoreholeRig || part.type == PartType::SteamEngine || part.type == PartType::Dynamo || part.type == PartType::Motor || part.type == PartType::Piston || part.type == PartType::SteamTurbine || part.type == PartType::Alternator) ? Int3{ 1, 0, 0 } : Int3{ 0, 0, 1 };
    const int* M = Orientation(part.orient);
    const int w[3] = { M[0] * local.x + M[1] * local.y + M[2] * local.z, M[3] * local.x + M[4] * local.y + M[5] * local.z, M[6] * local.x + M[7] * local.y + M[8] * local.z };
    const int axis = w[0] != 0 ? 0 : w[1] != 0 ? 1 : 2;
    out = RotationPartMsg{};
    out.part = partIndex;
    out.type = part.type;
    out.axisSign = w[axis] < 0 ? -1 : 1;
    const Cell c0 = cells[0];
    switch (part.type) {
    case PartType::Shaft: case PartType::StressGauge: out.geom = MakeShaft(c0, axis); break;
    case PartType::GantryShaft: // (#3839) a rotation consumer at the piston's per-RPM load, not a plain shaft: the contraption turns it on only while the carriage moves
        out.geom = MakeConsumer({ c0 }, axis, { { c0, FaceOf(axis, +1) }, { c0, FaceOf(axis, -1) } }, Rotation::kPiston, false);
        break;
    case PartType::Cogwheel: out.geom = MakeCog(c0, axis, false); break;
    case PartType::LargeCogwheel: out.geom = MakeCog(c0, axis, true); break;
    case PartType::Gearbox: out.geom = MakeGearbox(c0, axis); break;
    case PartType::HandCrank: out.geom = MakeSource({ c0 }, axis, { { c0, FaceOf(axis, +1) }, { c0, FaceOf(axis, -1) } }, kHandCrank, 0); break;
    case PartType::Windmill: out.geom = MakeSource({ c0 }, axis, { { c0, FaceOf(axis, +1) }, { c0, FaceOf(axis, -1) } }, Rotation::kWindmill, 0); break; // (#1270)
    case PartType::WaterWheel: { // (#1270) shafts join at its hub (footprint cell 4), both sides
        const Cell hub = cells.size() > 4 ? cells[4] : c0;
        out.geom = MakeSource(cells, axis, { { hub, FaceOf(axis, +1) }, { hub, FaceOf(axis, -1) } }, Rotation::kWaterWheel, 0);
        break;
    }
    case PartType::Bearing: // (#3839) one shaft port, on the back: the face opposite the one it turns things on
        out.geom = MakeConsumer({ c0 }, axis, { { c0, FaceOf(axis, -out.axisSign) } }, Rotation::kBearing, true); // always running, as Create's: it loads any turning shaft, body or not
        break;
    case PartType::Piston: // (#5665) a shaft line through two sides, across its facing, as Create's mechanical piston
        out.geom = MakeConsumer({ c0 }, axis, { { c0, FaceOf(axis, +1) }, { c0, FaceOf(axis, -1) } }, Rotation::kPiston, true); // always loads, as the bearing
        break;
    default: { // a machine: every outer face of its cells along its axis
        std::set<std::tuple<int, int, int>> in;
        for (const Cell& c : cells) in.insert({ c.x, c.y, c.z });
        std::vector<std::pair<Cell, int>> ports;
        for (const Cell& c : cells)
            for (int s : { -1, 1 }) {
                const Cell n = Neighbour(c, FaceOf(axis, s));
                if (!in.count({ n.x, n.y, n.z })) ports.push_back({ c, FaceOf(axis, s) });
            }
        if (part.type == PartType::Millstone || part.type == PartType::SteamLab || part.type == PartType::SteamAssembler)
            for (const Cell& c : cells) // (#3016) a side shaft port: also across the axis, on the four sides
                for (int a = 0; a < 3; ++a) {
                    if (a == axis) continue;
                    for (int s : { -1, 1 }) {
                        const Cell n = Neighbour(c, FaceOf(a, s));
                        if (!in.count({ n.x, n.y, n.z })) ports.push_back({ c, FaceOf(a, s) });
                    }
                }
        if (part.type == PartType::SteamEngine) out.geom = MakeSource(cells, axis, ports, Rotation::kSteamEngine, 0); // (#1271 L3) its speed from its boiler's steam
        else if (part.type == PartType::SteamTurbine) out.geom = MakeSource(cells, axis, ports, Rotation::kSteamTurbine, 0); // (#5966) likewise, from piped steam
        else if (part.type == PartType::Motor) out.geom = MakeSource(cells, axis, ports, Rotation::kMotor, 0); // its speed from the EU it gets
        else out.geom = MakeConsumer(cells, axis, ports, RotationPlot_Consumer(part.type), false);
        break;
    }
    }
    // (#5636) the speed limit of the parts that carry rotation; sources, machines and drives have none
    Rotation::Limited limited = Rotation::Limited::None;
    const int metal = IsSteelPart(part) ? 2 : IsIronPart(part) ? 1 : 0; // (#5966)
    const auto of = [metal](Rotation::Limited wood, Rotation::Limited iron, Rotation::Limited steel) { return metal == 2 ? steel : metal == 1 ? iron : wood; };
    switch (part.type) {
    case PartType::Shaft: limited = of(Rotation::Limited::WoodShaft, Rotation::Limited::IronShaft, Rotation::Limited::SteelShaft); break;
    case PartType::Cogwheel: limited = of(Rotation::Limited::WoodCog, Rotation::Limited::IronCog, Rotation::Limited::SteelCog); break;
    case PartType::LargeCogwheel: limited = of(Rotation::Limited::WoodLargeCog, Rotation::Limited::IronLargeCog, Rotation::Limited::SteelLargeCog); break;
    case PartType::Gearbox: limited = of(Rotation::Limited::WoodGearbox, Rotation::Limited::IronGearbox, Rotation::Limited::SteelGearbox); break;
    case PartType::StressGauge: limited = Rotation::Limited::StressGauge; break;
    default: break;
    }
    const int rpm = metal == 2 || part.type == PartType::StressGauge ? Rotation::kSteelLimitRpm : metal == 1 ? Rotation::kIronLimitRpm : Rotation::kWoodLimitRpm;
    if (limited != Rotation::Limited::None)
        for (Node& n : out.geom.nodes) { n.limitRpm = rpm; n.limited = limited; }
    return true;
}

void RotationPlot::Set(std::vector<RotationPartMsg> msgs) {
    std::unordered_map<int, int> held; // cranks still turning keep turning
    for (size_t i = 0; i < parts.size(); ++i) if (i < crankTicks.size() && crankTicks[i] > 0) held[parts[i].part] = crankTicks[i];
    std::unordered_map<int, int> sampled; // (#1270) wheels and windmills keep their last sampled speed
    for (size_t i = 0; i < parts.size(); ++i) if (i < sourceRpm.size() && sourceRpm[i] != 0) sampled[parts[i].part] = sourceRpm[i];
    std::unordered_map<int, int> sampledSu; // (#6008)
    for (size_t i = 0; i < parts.size(); ++i) if (i < sourceSu.size() && sourceSu[i] != 0) sampledSu[parts[i].part] = sourceSu[i];
    parts = std::move(msgs);
    byPart.clear();
    std::vector<Rotation::Part> geoms;
    geoms.reserve(parts.size());
    for (size_t i = 0; i < parts.size(); ++i) { byPart[parts[i].part] = (int)i; geoms.push_back(parts[i].geom); }
    pg = BuildPartGraph(geoms);
    layout = Rotation::Build(pg.graph);
    crankTicks.assign(parts.size(), 0);
    for (size_t i = 0; i < parts.size(); ++i) if (auto it = held.find(parts[i].part); it != held.end() && parts[i].type == PartType::HandCrank) crankTicks[i] = it->second;
    sourceRpm.assign(parts.size(), 0);
    for (size_t i = 0; i < parts.size(); ++i)
        if (auto it = sampled.find(parts[i].part); it != sampled.end() && RotationPlot_FedSource(parts[i].type)) sourceRpm[i] = it->second;
    sourceSu.assign(parts.size(), 0);
    for (size_t i = 0; i < parts.size(); ++i)
        if (auto it = sampledSu.find(parts[i].part); it != sampledSu.end() && parts[i].type == PartType::WaterWheel) sourceSu[i] = it->second;
    res = Result{};
    netRunning.assign(layout.nets.size(), 0);
    for (size_t v = 0; v < pg.graph.nodes.size() && v < layout.netOf.size(); ++v)
        if (pg.graph.nodes[v].kind == NodeKind::Consumer && pg.graph.nodes[v].running) ++netRunning[layout.netOf[v]];
    Rotation::Step(pg.graph, layout, res);
    ++solves;
    inputsChanged = false;
}

namespace {
int NodeOf(const RotationPlot& rp, int i) { return rp.pg.firstNode[i] + rp.parts[i].geom.mainNode; }
}

void RotationPlot::Hold(int part) {
    auto it = byPart.find(part);
    if (it != byPart.end() && parts[it->second].type == PartType::HandCrank) crankTicks[it->second] = kCrankHoldTicks;
}

void RotationPlot::SetRunning(int part, bool running) {
    auto it = byPart.find(part);
    if (it == byPart.end()) return;
    Node& n = pg.graph.nodes[NodeOf(*this, it->second)];
    if (n.kind != NodeKind::Consumer || n.running == running) return;
    n.running = running;
    inputsChanged = true;
    const int node = NodeOf(*this, it->second);
    if (node < (int)layout.netOf.size()) netRunning[layout.netOf[node]] += running ? 1 : -1;
}

bool RotationPlot::NetHasLoad(int part) const {
    auto it = byPart.find(part);
    if (it == byPart.end()) return false;
    const int n = NodeOf(*this, it->second);
    if (n >= (int)layout.netOf.size()) return false;
    return netRunning[layout.netOf[n]] > 0;
}

void RotationPlot::SetSourceRpm(int part, int rpm, int leastSu) {
    auto it = byPart.find(part);
    if (it == byPart.end()) return;
    const PartType t = parts[it->second].type;
    if (!RotationPlot_FedSource(t)) return;
    const int cap = t == PartType::WaterWheel ? Rotation::kWaterWheel.rpm : t == PartType::Windmill ? Rotation::kWindmill.rpm : t == PartType::SteamEngine ? Rotation::kSteamEngine.rpm : t == PartType::SteamTurbine ? Rotation::kSteamTurbine.rpm : Rotation::kMotor.rpm;
    sourceRpm[it->second] = std::clamp(rpm, -cap, cap);
    sourceSu[it->second] = t == PartType::WaterWheel ? std::max(0, leastSu) : 0;
}

void RotationPlot::Step(int dt) {
    for (size_t i = 0; i < parts.size(); ++i) {
        if (RotationPlot_FedSource(parts[i].type)) { // (#1270) as the main thread sampled it (#1271 L3: or the factory set it: steam engines, motors)
            int& cur = pg.graph.nodes[NodeOf(*this, (int)i)].sourceRpm;
            if (cur != sourceRpm[i]) { cur = sourceRpm[i]; inputsChanged = true; }
            int& su = pg.graph.nodes[NodeOf(*this, (int)i)].leastSu;
            if (su != sourceSu[i]) { su = sourceSu[i]; inputsChanged = true; }
            continue;
        }
        if (parts[i].type != PartType::HandCrank) continue;
        int& cur = pg.graph.nodes[NodeOf(*this, (int)i)].sourceRpm;
        const int want = crankTicks[i] > 0 ? parts[i].axisSign * kHandCrank.rpm : 0;
        if (cur != want) { cur = want; inputsChanged = true; }
        crankTicks[i] = std::max(0, crankTicks[i] - dt);
    }
    if (!inputsChanged && !cacheOff) { ++skips; return; }
    Rotation::Step(pg.graph, layout, res);
    ++solves;
    inputsChanged = false;
}

int64_t RotationPlot::SpeedMilli(int part) const {
    auto it = byPart.find(part);
    if (it == byPart.end()) return 0;
    const int n = NodeOf(*this, it->second);
    return n < (int)res.speedMilli.size() ? res.speedMilli[n] : 0;
}

Status RotationPlot::StatusOf(int part) const {
    auto it = byPart.find(part);
    if (it == byPart.end()) return Status::Stopped;
    const int n = NodeOf(*this, it->second);
    return n < (int)res.status.size() ? res.status[n] : Status::Stopped;
}

const NetResult* RotationPlot::NetOf(int part) const {
    auto it = byPart.find(part);
    if (it == byPart.end()) return nullptr;
    const int n = NodeOf(*this, it->second);
    if (n >= (int)layout.netOf.size()) return nullptr;
    const int net = layout.netOf[n];
    return net >= 0 && net < (int)res.nets.size() ? &res.nets[net] : nullptr;
}

int RotationPlot::ProgressPermille(int part) const {
    auto it = byPart.find(part);
    if (it == byPart.end()) return 0;
    return Rotation::ProgressPermille(RotationPlot_Consumer(parts[it->second].type), SpeedMilli(part), StatusOf(part));
}

int RotationPlot::NetId(int part) const {
    auto it = byPart.find(part);
    if (it == byPart.end()) return -1;
    const int n = NodeOf(*this, it->second);
    return n < (int)layout.netOf.size() ? layout.netOf[n] : -1;
}

std::vector<int> RotationPlot::FreeSourcePermille(const std::vector<int>& loading, const std::vector<std::pair<int, int>>& fed) const {
    Rotation::Graph g = pg.graph;
    for (size_t i = 0; i < parts.size(); ++i) {
        const PartType t = parts[i].type;
        if (t == PartType::WaterWheel || t == PartType::Windmill) { g.nodes[NodeOf(*this, (int)i)].sourceRpm = sourceRpm[i]; g.nodes[NodeOf(*this, (int)i)].leastSu = sourceSu[i]; }
        else if (t == PartType::HandCrank || t == PartType::SteamEngine || t == PartType::SteamTurbine || t == PartType::Motor) g.nodes[NodeOf(*this, (int)i)].sourceRpm = 0;
        else if (t == PartType::Dynamo || t == PartType::Alternator) g.nodes[NodeOf(*this, (int)i)].running = false; // last tick's flag: only `loading` loads
    }
    for (const auto& [part, rpm] : fed)
        if (auto it = byPart.find(part); it != byPart.end()) g.nodes[NodeOf(*this, it->second)].sourceRpm = rpm;
    for (int part : loading)
        if (auto it = byPart.find(part); it != byPart.end()) {
            Node& n = g.nodes[NodeOf(*this, it->second)];
            if (n.kind == NodeKind::Consumer) n.running = true;
        }
    Rotation::Result r;
    Rotation::Step(g, layout, r);
    std::vector<int> out(loading.size(), 0);
    for (size_t k = 0; k < loading.size(); ++k)
        if (auto it = byPart.find(loading[k]); it != byPart.end()) {
            const int n = NodeOf(*this, it->second);
            if (n < (int)r.speedMilli.size()) out[k] = Rotation::ProgressPermille(RotationPlot_Consumer(parts[it->second].type), r.speedMilli[n], r.status[n]);
        }
    return out;
}

uint64_t RotationPlot::Hash() const {
    uint64_t h = 1469598103934665603ull;
    auto mix = [&h](long long v) { h = (h ^ (uint64_t)v) * 1099511628211ull; };
    for (int64_t s : res.speedMilli) mix(s);
    for (Status s : res.status) mix((int)s);
    for (int c : crankTicks) mix(c);
    for (int r : sourceRpm) mix(r);
    for (size_t i = 0; i < sourceSu.size(); ++i) if (sourceSu[i]) { mix((long long)i); mix(sourceSu[i]); } // (#6008) only set ones: a plot without wheel power hashes as before
    return h;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1269): plot parts described as rotation parts, oriented, and stepped as the factory does ----
#include <gtest/gtest.h>

namespace {
int OrientFor(Int3 zTo) { return RotationPlot_OrientFor(zTo); }
// The part whose footprint starts at `at` (a turned part's origin is elsewhere: Footprint turns about the origin corner).
RotationPartMsg Describe(PartType t, Int3 at, int orient = 0, int index = 0) {
    RotationPartMsg m;
    EXPECT_TRUE(RotationPlot_Describe(RotationPlot_PartAt(t, at, orient), index, m));
    return m;
}
}

TEST(RotationPlot, ATurnedPartLandsOnTheCellAskedFor) {
    for (int o = 0; o < 24; ++o) {
        const RotationPartMsg m = Describe(PartType::Shaft, { 4, 5, 6 }, o);
        ASSERT_EQ(m.geom.cells.size(), 1u);
        EXPECT_TRUE(m.geom.cells[0] == (Rotation::Cell{ 4, 5, 6 })) << "orientation " << o;
    }
}

// (#5636, #5966) Iron is material 1, steel 2; any other byte (old worlds hold the build tool's last shape material) is wood.
TEST(RotationPlot, APartsMaterialSetsItsSpeedLimit) {
    const PartType types[] = { PartType::Shaft, PartType::Cogwheel, PartType::LargeCogwheel, PartType::Gearbox };
    for (const PartType t : types)
        for (const uint8_t material : { 0, 1, 2, 3, 7 }) {
            Part p = RotationPlot_PartAt(t, { 0, 0, 0 }, 0);
            p.material = material;
            RotationPartMsg m;
            ASSERT_TRUE(RotationPlot_Describe(p, 0, m));
            EXPECT_EQ(m.geom.nodes[0].limitRpm, material == 2 ? 1024 : material == 1 ? 256 : 128) << PartName(t) << " material " << (int)material;
            const std::string name = Rotation::LimitedName(m.geom.nodes[0].limited);
            const std::string prefix = material == 2 ? "steel " : material == 1 ? "iron " : "wooden ";
            EXPECT_EQ(name.substr(0, prefix.size()), prefix);
        }
    EXPECT_EQ(Describe(PartType::StressGauge, { 0, 0, 0 }).geom.nodes[0].limitRpm, 1024);
    EXPECT_EQ(Describe(PartType::Millstone, { 0, 0, 0 }).geom.nodes[0].limitRpm, 0) << "machines have none";
}

TEST(RotationPlot, PartsLieOnTheirTurnedAxis) {
    const RotationPartMsg z = Describe(PartType::Shaft, { 3, 1, 2 });
    EXPECT_EQ(z.geom.axis, 2);
    EXPECT_EQ(z.axisSign, 1);
    const RotationPartMsg x = Describe(PartType::Shaft, { 0, 0, 0 }, OrientFor({ -1, 0, 0 }));
    EXPECT_EQ(x.geom.axis, 0);
    EXPECT_EQ(x.axisSign, -1);
    const RotationPartMsg mill = Describe(PartType::Millstone, { 0, 0, 0 });
    EXPECT_EQ(mill.geom.axis, 1);
    EXPECT_EQ(mill.geom.cells.size(), 8u);
    EXPECT_EQ(mill.geom.ports.size(), 24u) << "four cells on top (+y), four underneath (-y), sixteen across the four sides (#3016)";
    EXPECT_EQ(Describe(PartType::Press, { 0, 0, 0 }).geom.axis, 0);
    RotationPartMsg none;
    EXPECT_FALSE(RotationPlot_Describe(Part{ PartType::Cube, { 0, 0, 0 }, 0 }, 0, none));
}

TEST(RotationPlot, ACrankTurnsAMillstoneWhileHeld) {
    const int up = OrientFor({ 0, 1, 0 });
    std::vector<RotationPartMsg> msgs = {
        Describe(PartType::Millstone, { 0, 0, 0 }, 0, 10),
        Describe(PartType::Shaft, { 0, 2, 0 }, up, 11),
        Describe(PartType::HandCrank, { 0, 3, 0 }, up, 12),
    };
    RotationPlot rp;
    rp.Set(msgs);
    rp.SetRunning(10, true);
    rp.Step(1);
    EXPECT_EQ(rp.SpeedMilli(10), 0) << "nobody holds the crank";
    rp.Hold(12);
    rp.Step(1);
    EXPECT_EQ(std::abs(rp.SpeedMilli(10)), 32000);
    EXPECT_EQ(rp.StatusOf(10), Status::Running);
    EXPECT_EQ(rp.ProgressPermille(10), 1000);
    ASSERT_NE(rp.NetOf(11), nullptr);
    EXPECT_EQ(rp.NetOf(11)->capacity, 256);
    for (int t = 0; t < kCrankHoldTicks; ++t) rp.Step(1);
    EXPECT_EQ(rp.SpeedMilli(10), 0) << "let go: it stops";
    // A layout change while held keeps the crank turning.
    rp.Hold(12);
    rp.Set(msgs);
    rp.SetRunning(10, true);
    rp.Step(1);
    EXPECT_EQ(std::abs(rp.SpeedMilli(10)), 32000);
}

TEST(RotationPlot, FiveMillstonesOnOneCrankAreTooSlow) {
    // A horizontal crank line along x with millstones under it would not join (they turn about y); a vertical shaft down
    // through a stack of millstones does: each passes rotation through its top and bottom faces.
    const int up = OrientFor({ 0, 1, 0 });
    std::vector<RotationPartMsg> msgs;
    for (int k = 0; k < 5; ++k) msgs.push_back(Describe(PartType::Millstone, { 0, 2 * k, 0 }, 0, k));
    msgs.push_back(Describe(PartType::HandCrank, { 0, 10, 0 }, up, 9));
    RotationPlot rp;
    rp.Set(msgs);
    for (int k = 0; k < 5; ++k) rp.SetRunning(k, true);
    rp.Hold(9);
    rp.Step(1);
    ASSERT_NE(rp.NetOf(0), nullptr);
    EXPECT_EQ(rp.NetOf(0)->ratio, 400);                // 256 SU against 5 x 128
    EXPECT_EQ(std::abs(rp.SpeedMilli(0)), 12800);
    EXPECT_EQ(rp.StatusOf(0), Status::TooSlow);
    EXPECT_EQ(rp.ProgressPermille(0), 0);
    rp.SetRunning(3, false); rp.SetRunning(4, false);  // two go idle: 3 x 128 = 384 on 256
    rp.Hold(9);
    rp.Step(1);
    EXPECT_EQ(rp.StatusOf(0), Status::Slowed);
    EXPECT_EQ(rp.ProgressPermille(0), 666);
}

TEST(RotationPlot, ASideShaftDrivesAYAxisMachine) {
    // The millstone, steam lab and steam assembler turn about y, yet a shaft along x joins them through their side ports (#3016).
    for (PartType t : { PartType::Millstone, PartType::SteamLab, PartType::SteamAssembler }) {
        RotationPlot rp;
        std::vector<RotationPartMsg> msgs = {
            Describe(t, { 0, 0, 0 }, 0, 10),
            Describe(PartType::Shaft, { 2, 0, 0 }, OrientFor({ 1, 0, 0 }), 11),
            Describe(PartType::HandCrank, { 3, 0, 0 }, OrientFor({ 1, 0, 0 }), 12),
        };
        rp.Set(msgs);
        rp.SetRunning(10, true);
        rp.Hold(12);
        rp.Step(1);
        EXPECT_EQ(std::abs(rp.SpeedMilli(10)), 32000) << "(int)t";
        EXPECT_EQ(rp.StatusOf(10), Status::Running) << "(int)t";
        ASSERT_NE(rp.NetOf(11), nullptr) << "(int)t";
        EXPECT_EQ(rp.NetOf(11)->capacity, 256) << "(int)t" << "8 SU/RPM x 32 RPM";
        EXPECT_EQ(rp.NetOf(11)->demandMilli, 4 * 32000) << "(int)t" << "4 SU/RPM x 32000 milli-RPM";
    }
}

TEST(RotationPlot, AWaterWheelAndAWindmillTurnAtTheirSampledSpeed) {
    std::vector<RotationPartMsg> msgs = {
        Describe(PartType::WaterWheel, { 0, 0, 0 }, 0, 1),  // 3 x 3 cells in z = 0, its hub at (1, 1, 0)
        Describe(PartType::Shaft, { 1, 1, 1 }, 0, 2),       // on its hub, along z
        Describe(PartType::Windmill, { 5, 5, 5 }, 0, 3),
        Describe(PartType::Shaft, { 5, 5, 4 }, 0, 4),
    };
    EXPECT_EQ(msgs[0].geom.cells.size(), 9u);
    EXPECT_EQ(msgs[0].geom.ports.size(), 2u) << "shafts join only at the hub";
    RotationPlot rp;
    rp.Set(msgs);
    rp.Step(1);
    EXPECT_EQ(rp.SpeedMilli(2), 0) << "nothing sampled yet: still water, calm";
    rp.SetSourceRpm(1, 12); rp.SetSourceRpm(3, -16);
    rp.Step(1);
    EXPECT_EQ(rp.SpeedMilli(2), 12000);
    ASSERT_NE(rp.NetOf(2), nullptr);
    EXPECT_EQ(rp.NetOf(2)->capacity, Rotation::kWaterWheel.suPerRpm * 12);
    EXPECT_EQ(rp.SpeedMilli(4), -16000);
    EXPECT_EQ(rp.NetOf(4)->capacity, 1024) << "four sails of 256 SU at full wind";
    rp.SetSourceRpm(1, 12, 900);                         // (#6008) power from flow and drop: more capacity, the same speed
    rp.Step(1);
    EXPECT_EQ(rp.NetOf(2)->capacity, 900);
    EXPECT_EQ(rp.SpeedMilli(2), 12000);
    rp.SetSourceRpm(1, 12, 100);                         // never under the RPM-based capacity
    rp.Step(1);
    EXPECT_EQ(rp.NetOf(2)->capacity, Rotation::kWaterWheel.suPerRpm * 12);
    rp.SetSourceRpm(1, 0, 900);                          // a wheel that stands gives nothing
    rp.Step(1);
    EXPECT_EQ(rp.NetOf(2)->capacity, 0);
    rp.SetSourceRpm(1, 40);                              // a flood: capped at the wheel's top speed
    rp.Step(1);
    EXPECT_EQ(rp.SpeedMilli(2), Rotation::kWaterWheel.rpm * 1000);
    rp.Set(msgs);                                        // a layout change keeps the sampled speeds
    rp.Step(1);
    EXPECT_EQ(rp.SpeedMilli(2), Rotation::kWaterWheel.rpm * 1000);
    rp.SetSourceRpm(2, 30);                              // a shaft is no source: ignored
    rp.Step(1);
    EXPECT_EQ(rp.SpeedMilli(2), Rotation::kWaterWheel.rpm * 1000);
}

// (#4873) The cached Step (skip when no source speed or running flag changed) gives the full solve's answer every tick.
TEST(RotationPlot, CachedStepMatchesAFullSolveEveryTickAndSkipsUnchangedOnes) {
    const int up = OrientFor({ 0, 1, 0 });
    auto layout = [&](int millstones) {
        std::vector<RotationPartMsg> msgs;
        for (int k = 0; k < millstones; ++k) msgs.push_back(Describe(PartType::Millstone, { 0, 2 * k, 0 }, 0, k));
        msgs.push_back(Describe(PartType::HandCrank, { 0, 2 * millstones, 0 }, up, 9));
        msgs.push_back(Describe(PartType::WaterWheel, { 20, 20, 0 }, 0, 20));  // a separate fed net: wheel hub at (21, 21, 0)
        msgs.push_back(Describe(PartType::Shaft, { 21, 21, 1 }, 0, 21));
        return msgs;
    };
    RotationPlot cached, full;
    full.cacheOff = true;
    cached.Set(layout(3)); full.Set(layout(3));
    for (int tick = 0; tick < 40; ++tick) {
        for (RotationPlot* rp : { &cached, &full }) {
            if (tick == 3) rp->SetSourceRpm(20, 12);                  // a fed source starts turning
            if (tick == 10) rp->SetSourceRpm(20, 20);                 // and changes speed (ticks 4-9 and 11-29 hold it)
            if (tick == 30) rp->SetSourceRpm(20, 0);                  // then stops
            if (tick == 5 || tick == 6) rp->Hold(9);                  // the crank starts, then runs out
            if (tick >= 2 && tick < 12) rp->SetRunning(0, true);      // a wake: one millstone gets work
            if (tick == 8) rp->SetRunning(1, true);                   // a second: the net slows
            if (tick == 15) rp->SetRunning(0, false);                 // and goes idle again
            if (tick == 20) { rp->Set(layout(4)); rp->Hold(9); }      // carry-over: a Set while a crank hold is active keeps the crank turning, and the new layout must be re-solved; topology change (a fourth millstone) while held
            if (tick == 22) rp->SetRunning(3, true);
            rp->Step(1);
        }
        EXPECT_EQ(cached.Hash(), full.Hash()) << "tick " << tick;
        EXPECT_EQ(cached.res.speedMilli, full.res.speedMilli) << "tick " << tick;
        EXPECT_EQ(cached.res.nominalMilli, full.res.nominalMilli) << "tick " << tick;
        for (int part : { 0, 1, 2, 3, 9, 21 }) {
            EXPECT_EQ(cached.NetHasLoad(part), full.NetHasLoad(part)) << "tick " << tick << " part " << part;
            EXPECT_EQ(cached.StatusOf(part), full.StatusOf(part)) << "tick " << tick << " part " << part;
        }
    }
    EXPECT_EQ(full.skips, 0);
    EXPECT_GT(cached.skips, 20) << "most ticks change nothing";
    EXPECT_LT(cached.solves, full.solves);
    EXPECT_EQ(cached.solves + cached.skips, full.solves) << "every tick is either a solve or a skip";
}

// (#3839) A GantryShaft loads only while running, at the piston's 4 SU/RPM; three on one crank overstress the net.
TEST(RotationPlot, AGantryShaftLoadsOnlyWhileRunningAndSlowsAnOverstressedNet) {
    const int x = OrientFor({ 1, 0, 0 });
    std::vector<RotationPartMsg> msgs = {
        Describe(PartType::HandCrank, { -1, 0, 0 }, x, 0),
        Describe(PartType::GantryShaft, { 0, 0, 0 }, x, 1),
        Describe(PartType::GantryShaft, { 1, 0, 0 }, x, 2),
        Describe(PartType::GantryShaft, { 2, 0, 0 }, x, 3),
    };
    RotationPlot rp;
    rp.Set(msgs);
    rp.Hold(0);
    rp.Step(1);
    ASSERT_NE(rp.NetOf(1), nullptr);
    EXPECT_EQ(rp.NetOf(1)->demandMilli, 0) << "not running yet";
    rp.SetRunning(1, true);
    rp.Hold(0);
    rp.Step(1);
    EXPECT_EQ(rp.NetOf(1)->demandMilli, 4 * 32000) << "4 SU/RPM x 32000 milli-RPM";
    EXPECT_EQ(std::abs(rp.SpeedMilli(1)), 32000);
    rp.SetRunning(2, true);
    rp.SetRunning(3, true);
    rp.Hold(0);
    rp.Step(1);
    EXPECT_EQ(rp.NetOf(1)->demandMilli, 3 * 4 * 32000);
    EXPECT_EQ(rp.NetOf(1)->ratio, 666);
    EXPECT_EQ(std::abs(rp.SpeedMilli(1)), 21312); // 32000 x ratio 666 / 1000
    EXPECT_EQ(rp.StatusOf(1), Status::Slowed);
    rp.SetRunning(1, false);
    rp.SetRunning(2, false);
    rp.SetRunning(3, false);
    rp.Hold(0);
    rp.Step(1);
    EXPECT_EQ(rp.NetOf(1)->demandMilli, 0);
}
#endif
