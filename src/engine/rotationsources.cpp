#include "rotationsources.h"
#include "factory.h"
#include "fluid.h"
#include "plots.h"
#include "rotationplot.h"
#include "s0world.h"
#include "scene.h"
#include "simclock.h"
#include "voxel.h"
#include "wheelreach.h"
#include "wind.h"
#include "world.h"
#include "worldtypes.h"
#include "profiler.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <string>
#include <unordered_map>
#include <vector>

// Water wheels and windmills (#1270). See rotationsources.h.

namespace RotationSources {

int WaterWheelRpm(Vector3 v, Vector3 axis, Vector3 up) {
    // The rim's bottom point sits at r = -R up from the hub; turning at w about the axis it moves at w x r = -w R (axis x up).
    // Carried by the water there: w = -(v . (axis x up)) / R, less the slip.
    const Vector3 t = Vector3CrossProduct(axis, up);
    const float omega = -Vector3DotProduct(v, t) / kWheelRadius * kWheelSlip; // rad/s
    const float rpm = omega * 60.0f / (2.0f * PI);
    const int cap = Rotation::kWaterWheel.rpm;
    return std::clamp((int)lroundf(rpm), -cap, cap);
}

int WheelPowerSu(const WheelReach::Section& s, float alongMps) {
    return (int)lroundf(kWheelSuPerM4s * WheelReach::PowerM4s(s, alongMps, kWheelDipArea, kStillMps, kWheelMaxHeadM));
}

int WindmillRpm(float s) {
    if (!(s >= kWindCutInMps)) return 0;
    const float f = std::min(1.0f, s / kWindFullMps);
    return std::max(1, (int)lroundf(f * Rotation::kWindmill.rpm));
}

int LowestRpm(const std::deque<int>& w) {
    if (w.empty()) return 0;
    bool pos = false, neg = false;
    int lowest = w.front();
    for (int r : w) { pos |= r > 0; neg |= r < 0; if (std::abs(r) < std::abs(lowest)) lowest = r; }
    return pos && neg ? 0 : lowest;
}

} // namespace RotationSources

namespace {
using namespace RotationSources;

struct Source {
    int part = -1;
    PartType type = PartType::Count;
    Vector3 at{};        // body-local: the bottom of a wheel's rim / a windmill's hub
    Vector3 axis{};      // body-local: the plot axis it turns about (+)
    Vector3 up{};        // body-local: the plot's up
    int sent = 0x7fffffff;
    int sentSu = 0;
    std::deque<int> window, suWindow; // recent samples (water wheels): RPM, power SU
};
struct PlotSources { uint32_t version = 0xFFFFFFFFu; std::vector<Source> sources; };
std::unordered_map<uint64_t, PlotSources> cache; // by body id ^ plot id
double lastSample = -1e9;
bool windOverride = false;
float windOverrideSpeed = 0.0f;

// Where a source is sampled, body-local.
Vector3 SampleAt(const Plot& plot, PartType type, const RotationPartMsg& rm) {
    const Rotation::Cell hub = type == PartType::WaterWheel && rm.geom.cells.size() > 4 ? rm.geom.cells[4] : rm.geom.cells[0];
    Vector3 c = { (hub.x + 0.5f) * kCellSize, (hub.y + 0.5f) * kCellSize, (hub.z + 0.5f) * kCellSize };
    if (type == PartType::WaterWheel) c.y -= kWheelRadius * 0.8f; // just inside the rim's bottom, where it dips
    return plot.toBody(c);
}

// The water's velocity (body-local m/s) at a wheel's dip point: where S0 answers (#5989; the old water under its window is
// hidden), what its flow and drop give across the wheel (#6008, wheelreach.h); else simulated water where a simulated cell decides, else the generated river's current.
// live: S0 or simulated water. su: the capacity the water's power gives (S0 only, else 0).
Vector3 WheelWater(Planetoid& body, Vector3 at, Vector3 axis, Vector3 up, bool& live, int& su) {
    su = 0;
    s0spot::Sample s0;
    const bool inS0 = s0world::Query(body, at, s0);
    live = inS0 || Fluid::Simulated(body, at);
    if (inS0) {
        if (!s0.underwater) return {};
        const Vector3 t = Vector3CrossProduct(axis, up);
        const WheelReach::Section reach = WheelReach::Ask(
            [&body](Vector3 p, s0spot::Sample& out) { return s0world::Query(body, p, out); }, at, axis, up, kWheelRadius);
        const float along = Vector3DotProduct(s0.velocity, t);
        su = WheelPowerSu(reach, along);
        return Vector3Scale(t, WheelReach::Speed(reach, along, kWheelDipArea, kStillMps));
    }
    if (live) return Vector3Scale(Fluid::FlowAt(body, at, 1.0f), 1.0f / kWheelDipArea);
    const Vector3 w = RiverCurrent(&body, body.toWorld(at));
    return Vector3Scale(body.dirToLocal(w), Vector3Length(w)); // dirToLocal normalizes (#2205)
}

Vector3 AxisOf(const Plot& plot, const RotationPartMsg& rm) {
    return rm.geom.axis == 0 ? plot.east : rm.geom.axis == 1 ? plot.up : plot.north;
}

void Rebuild(const Plot& plot, PlotSources& ps) {
    const bool probeOn = PartsProbe_On(); // (#3564) gate on the env flag: Windows test processes read GetTime() ~0 (kb core.gotcha-headless-gettime)
    const double probeRS0 = probeOn ? GetTime() : 0.0;
    std::unordered_map<int, Source> old;
    for (Source& s : ps.sources) old[s.part] = std::move(s);
    ps.version = plot.version;
    ps.sources.clear();
    for (size_t i = 0; i < plot.parts.size(); ++i) {
        const Part& p = plot.parts[i];
        if (p.type != PartType::WaterWheel && p.type != PartType::Windmill) continue;
        RotationPartMsg rm;
        if (!RotationPlot_Describe(p, (int)i, rm) || rm.geom.cells.empty()) continue;
        Source s;
        if (auto it = old.find((int)i); it != old.end() && it->second.type == p.type) s = std::move(it->second);
        s.part = (int)i; s.type = p.type;
        s.at = SampleAt(plot, p.type, rm);
        s.axis = AxisOf(plot, rm);
        s.up = plot.up;
        ps.sources.push_back(std::move(s));
    }
    if (probeOn) Profiler_Sample("probe:rotsrc rebuild", (GetTime() - probeRS0) * 1000.0); // (#3564)
}

int Sample(Planetoid& body, Source& s, bool near, int& su) {
    su = 0;
    if (s.type == PartType::Windmill) {
        float speed = windOverrideSpeed;
        if (!windOverride) {
            float height = 10.0f;
            if (const auto* pf = dynamic_cast<const PlanetField*>(body.field.get())) {
                const float len = Vector3Length(s.at);
                if (len > 1.0f) height = std::max(1.0f, len - (pf->radius + pf->elevation(Vector3Scale(s.at, 1.0f / len))));
            }
            speed = Vector3Length(Wind_At(body, s.at, height, true));
        }
        return WindmillRpm(speed);
    }
    bool live = false;
    const Vector3 v = WheelWater(body, s.at, s.axis, s.up, live, su);
    const int rpm = WaterWheelRpm(v, s.axis, s.up);
    s.window.push_back(rpm);
    s.suWindow.push_back(su);
    while ((int)s.window.size() > kFarWindow) s.window.pop_front();
    while ((int)s.suWindow.size() > kFarWindow) s.suWindow.pop_front();
    if (near || !live) return rpm;
    su = *std::min_element(s.suWindow.begin(), s.suWindow.end());
    return LowestRpm(s.window); // (2.9) far on live water: the lowest of the last minute
}
} // namespace

const char* RotationSources_WheelHint(Planetoid& body, const Plot& plot, int part) {
    RotationPartMsg rm;
    if (part < 0 || part >= (int)plot.parts.size() || !RotationPlot_Describe(plot.parts[part], part, rm) || rm.geom.cells.empty()) return nullptr;
    const Vector3 at = SampleAt(plot, PartType::WaterWheel, rm);
    bool live = false;
    int su = 0;
    if (Vector3Length(WheelWater(body, at, AxisOf(plot, rm), plot.up, live, su)) >= kStillMps) return nullptr;
    return IsUnderwaterAt(body, at) ? "No current" : "Not in the water";
}

void RotationSources_Reset() { cache.clear(); lastSample = -1e9; }
void RotationSources_SetWindOverride(bool on, float speed) { windOverride = on; windOverrideSpeed = speed; }

void RotationSources_Update(Scene& world) {
    const double now = SimTime();
    if (now < lastSample) lastSample = -1e9; // the clock went back (a load)
    if (now - lastSample < kSampleSeconds) return;
    lastSample = now;
    for (auto& obj : world.objects) {
        auto* body = dynamic_cast<Planetoid*>(obj.get());
        if (!body || !body->plots) continue;
        const Vector3 camBody = body->toLocal(world.camera.position);
        for (auto& pl : body->plots->plots) {
            PlotSources& ps = cache[(body->id * 1315423911ull) ^ pl->id];
            if (ps.version != pl->version) Rebuild(*pl, ps);
            if (ps.sources.empty()) continue;
            const bool near = Vector3Distance(pl->toBody({ 0, 0, 0 }), camBody) < kNearMetres;
            for (Source& s : ps.sources) {
                int su = 0;
                const int rpm = Sample(*body, s, near, su);
                if (rpm != s.sent || su != s.sentSu) { Factory::SetSourceRpm(body->id, pl->id, s.part, rpm, su); s.sent = rpm; s.sentSu = su; }
            }
        }
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1270): the wheel and windmill speed rules ----
#include <gtest/gtest.h>

TEST(RotationSources, AWheelTurnsWithTheWaterAcrossItsAxis) {
    const Vector3 up = { 0, 1, 0 }, axisZ = { 0, 0, 1 };
    // 1 m/s along +x under a wheel on the z axis: w = -(v . (z x y)) / R x 0.8 = -(1 . -1) / 0.75 x 0.8 = 1.07 rad/s = 10.2 RPM.
    EXPECT_EQ(RotationSources::WaterWheelRpm({ 1, 0, 0 }, axisZ, up), 10);
    EXPECT_EQ(RotationSources::WaterWheelRpm({ -1, 0, 0 }, axisZ, up), -10) << "the other way";
    EXPECT_EQ(RotationSources::WaterWheelRpm({ 0, 0, 1 }, axisZ, up), 0) << "water along the axis turns nothing";
    EXPECT_EQ(RotationSources::WaterWheelRpm({ 1, 0, 0 }, up, up), 0) << "a wheel lying flat";
    EXPECT_EQ(RotationSources::WaterWheelRpm({ 5, 0, 0 }, axisZ, up), Rotation::kWaterWheel.rpm) << "a flood: capped";
    EXPECT_EQ(RotationSources::WaterWheelRpm({ 0, 0, 0 }, axisZ, up), 0) << "still water";
}

// (#6008) Under S0 the wheel is given flow and drop (wheelreach.h), not the velocity at its dip point.
TEST(RotationSources, UnderS0ASlopedRiverTurnsAWheelFasterThanItsSurfaceSpeed) {
    constexpr float kR = 60000.0f, kFloor = 60600.0f;
    s0spot::Inputs in; // 48 x 48 x 8 on +Y: a walled 3 m channel, its bed at 1 m, deeper in its east half: it runs west
    in.radius = kR;
    in.floorRadius = kFloor;
    in.east = { 1, 0, 0 }; in.north = { 0, 0, -1 }; in.up = { 0, 1, 0 };
    in.rock = swe::Terrain3(48, 48, 8);
    in.bedUm.assign(48 * 48, 5000000);
    in.lakeUm.assign(48 * 48, 0);
    in.sourceMm3s.assign(48 * 48, 0);
    for (int j = 0; j < 48; ++j)
        for (int i = 0; i < 48; ++i) {
            const size_t q = (size_t)j * 48 + i;
            if (j >= 23 && j <= 25) { in.bedUm[q] = 1000000; in.lakeUm[q] = i > 24 ? 1600000 : 1200000; }
            for (int k = 0; k < (int)(in.bedUm[q] / 1000000); ++k) in.rock.set(i, j, k, true);
        }
    Planetoid body("s0wheel", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, kR);
    auto spot = std::make_unique<s0spot::Spot>(std::move(in));
    for (int n = 0; n < 20; ++n) spot->Tick();
    s0spot::Install(std::move(spot), body.id);

    // the dip point over the middle of column (24, 24), under both surfaces; the axle north, so the wheel's plane is east
    const Vector3 at = Vector3Scale(Vector3Normalize({ 0.5f / kR, 1.0f, -0.5f / kR }), kFloor + 1.9f);
    const Vector3 up = { 0, 1, 0 }, axis = { 0, 0, -1 };
    s0spot::Sample dip;
    const bool answered = s0world::Query(body, at, dip);
    bool live = false;
    int su = 0;
    const Vector3 v = WheelWater(body, at, axis, up, live, su);
    s0spot::Reset();

    ASSERT_TRUE(answered && dip.underwater);
    const int surface = RotationSources::WaterWheelRpm(dip.velocity, axis, up);
    ASSERT_NE(surface, 0);
    EXPECT_GT(std::abs(RotationSources::WaterWheelRpm(v, axis, up)), std::abs(surface));
    EXPECT_GT(su, 0) << "and it has power from S0's flow";
}

TEST(RotationSources, AWindmillNeedsTheCutInAndTopsOutAtFullWind) {
    EXPECT_EQ(RotationSources::WindmillRpm(0.0f), 0);
    EXPECT_EQ(RotationSources::WindmillRpm(1.4f), 0);
    EXPECT_EQ(RotationSources::WindmillRpm(4.0f), 8);
    EXPECT_EQ(RotationSources::WindmillRpm(8.0f), Rotation::kWindmill.rpm);
    EXPECT_EQ(RotationSources::WindmillRpm(30.0f), Rotation::kWindmill.rpm);
}

TEST(RotationSources, AFarWheelUsesTheLowestOfTheLastMinute) {
    EXPECT_EQ(RotationSources::LowestRpm({}), 0);
    EXPECT_EQ(RotationSources::LowestRpm({ 12, 9, 14 }), 9);
    EXPECT_EQ(RotationSources::LowestRpm({ -12, -9, -14 }), -9);
    EXPECT_EQ(RotationSources::LowestRpm({ 12, -3, 14 }), 0) << "it turned both ways: nothing counted on";
}

#include <stdlib.h>
#ifndef _WIN32
#include <unistd.h>
#endif
namespace {
void SetProbeEnv(bool on) {
    const std::string name = "RAYLIBGAME_PARTS_PROBE";
#ifdef _WIN32
    _putenv(on ? (name + "=1").c_str() : (name + "=").c_str());
#else
    if (on) setenv(name.c_str(), "1", 1);
    else unsetenv(name.c_str());
#endif
    PartsProbe_Refresh(); // (#4862) PartsProbe_On() caches the env
}
} // namespace

// (#3564) Rebuild is timed into the probe zone only when RAYLIBGAME_PARTS_PROBE is set.
TEST(RotationSources, RebuildIsTimedUnderTheProbe) {
    Profiler_Enable(true);
    Profiler_Reset();
    PlotSet set;
    Plot* plot = set.createAt(1, Vector3{ 0, 100, 0 });
    PlotSources ps;

    SetProbeEnv(false);
    Profiler_Reset();
    Rebuild(*plot, ps);
    EXPECT_LT(Profiler_ZoneMeanMs("probe:rotsrc rebuild"), 0.0) << "env off: not timed";

    SetProbeEnv(true);
    Profiler_Reset();
    Rebuild(*plot, ps);
    EXPECT_GE(Profiler_ZoneMeanMs("probe:rotsrc rebuild"), 0.0) << "env on: timed";

    SetProbeEnv(false);
    Profiler_Enable(false);
}
#endif
