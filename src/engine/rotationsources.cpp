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
#include <cstdlib>
#include <map>
#include <string>
#include <tuple>
#include <unordered_set>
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

// (#6429) The 1 m columns round a wheel: a tangent frame from its dip point alone, so a load gets the same one.
struct Frame { Vector3 up, east, north; float r; };
Frame FrameAt(Vector3 at) {
    const Vector3 up = Vector3Normalize(at);
    const Vector3 east = Vector3Normalize(Vector3CrossProduct(std::fabs(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }, up));
    return { up, east, Vector3CrossProduct(up, east), Vector3Length(at) };
}
uint16_t CellKey(int i, int j) { return (uint16_t)((i + 128) << 8 | (j + 128)); }
int CellI(uint16_t c) { return (c >> 8) - 128; }
int CellJ(uint16_t c) { return (c & 255) - 128; }
Vector3 CellPoint(const Frame& f, int i, int j, float r) {
    const Vector3 d = Vector3Add(Vector3Scale(f.up, f.r), Vector3Add(Vector3Scale(f.east, (float)i), Vector3Scale(f.north, (float)j)));
    return Vector3Scale(Vector3Normalize(d), r);
}

using HeldKey = std::tuple<uint64_t, uint32_t, int>; // body, plot, part
struct HeldAt { Held held; Vector3 at{}; };           // at: the wheel's dip point (zero until its plot is sampled after a load)
std::map<HeldKey, HeldAt> holds;
std::map<HeldKey, std::pair<int, int>> nearPending; // loaded, not yet taken: rpm, su
} // namespace

bool RotationSources::WalkFeed(Vector3 at, const Feed& feed, Held& out) {
    const Frame f = FrameAt(at);
    const Column start = feed.column(at);
    if (start.wet != Wet::Yes || feed.generated(at)) return false;
    struct Step { int i, j; float surfR; };
    std::vector<Step> open{ { 0, 0, start.surfR } };
    std::unordered_set<uint16_t> seen{ CellKey(0, 0) };
    out.cells = { CellKey(0, 0) };
    for (size_t n = 0; n < open.size(); ++n) { // breadth first: the nearest generated water
        const Step from = open[n];
        constexpr int kSide[4][2] = { { 1, 0 }, { -1, 0 }, { 0, 1 }, { 0, -1 } };
        for (const auto& side : kSide) {
            const int i = from.i + side[0], j = from.j + side[1];
            if (std::abs(i) > kFeedWalkM || std::abs(j) > kFeedWalkM || !seen.insert(CellKey(i, j)).second) continue;
            const Vector3 p = CellPoint(f, i, j, from.surfR + 1.0f); // upstream beds are higher: ask from above
            const Column col = feed.column(p);
            if (col.wet != Wet::Dry && feed.generated(p)) { // unknown: never visited, so it stands as generated
                out.source = p;
                return true;
            }
            if (col.wet != Wet::Yes) continue;
            if ((int)out.cells.size() >= kFeedCells) return false;
            out.cells.push_back(CellKey(i, j));
            open.push_back({ i, j, col.surfR });
        }
    }
    return false;
}

namespace {

struct Source {
    int part = -1;
    PartType type = PartType::Count;
    Vector3 at{};        // body-local: the bottom of a wheel's rim / a windmill's hub
    Vector3 axis{};      // body-local: the plot axis it turns about (+)
    Vector3 up{};        // body-local: the plot's up
    int sent = 0x7fffffff;
    int sentSu = 0;
    std::deque<int> window, suWindow; // recent samples (water wheels): RPM, power SU
    std::deque<int> s0Window, s0Su;   // (#6429) the samples S0 gave
    bool wasS0 = false;               // S0 has answered since the last walk
    bool away = false;                // the held value was served at the last sample out of S0
    int fresh = 0;                    // close samples since then
    int ease = 0, easeRpm = 0, easeSu = 0;
    int tries = 0;                    // walks that found nothing since S0 last answered
    int settle = 0;                   // close samples still to come after an edit before anything can be held
};
struct PlotSources { uint32_t version = 0xFFFFFFFFu; uint64_t body = 0; uint32_t plot = 0; std::vector<Source> sources; };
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

// (#6429) One sample of a wheel that S0-only owns: the held speed while it is out of S0, the ease back from it in S0.
// noWindow: no window of S0's stands at the wheel. close: the player is within kHoldNearM; only those samples count, as a
// wheel near the window's edge reads a cut channel (0, or the wrong way), and the window can come back there after leaving.
int HeldSample(const HeldKey& key, Source& s, bool inS0, bool noWindow, int rpm, int& su, const Feed& feed, bool close = true) {
    if (const auto p = nearPending.find(key); p != nearPending.end() && (inS0 || noWindow)) {
        if (s.s0Window.empty() && s.settle == 0) { s.s0Window = { p->second.first }; s.s0Su = { p->second.second }; s.wasS0 = true; }
        nearPending.erase(p);
    }
    auto it = holds.find(key);
    if (inS0) {
        if (s.away) {
            s.away = false;
            s.fresh = 0;
            if (it != holds.end()) { s.ease = kEaseSamples; s.easeRpm = it->second.held.rpm; s.easeSu = it->second.held.su; }
        }
        s.tries = 0;
        if (close) {
            if (s.settle > 0) --s.settle;
            s.wasS0 = s.settle == 0;
            s.s0Window.push_back(rpm);
            s.s0Su.push_back(su);
            while ((int)s.s0Window.size() > kFarWindow) { s.s0Window.pop_front(); s.s0Su.pop_front(); }
            // the held value goes once a new minute replaces it: all of it steady, or all of it still. A shorter visit (or
            // one that saw the flow come back up after the window reloaded) leaves it.
            if (it != holds.end() && ++s.fresh >= kFarWindow &&
                (LowestRpm(s.s0Window) != 0 || std::all_of(s.s0Window.begin(), s.s0Window.end(), [](int r) { return r == 0; })))
                holds.erase(it);
        }
        if (s.ease > 0) {
            rpm += (s.easeRpm - rpm) * s.ease / kEaseSamples;
            su += (s.easeSu - su) * s.ease / kEaseSamples;
            --s.ease;
        }
        return rpm;
    }
    s.ease = 0;
    if (it == holds.end()) {
        if (!s.wasS0 || !noWindow) return rpm;
        Held h;
        h.rpm = LowestRpm(s.s0Window);
        if (h.rpm == 0 || !WalkFeed(s.at, feed, h)) { // at leaving only: a few tries, then nothing is held
            if (h.rpm == 0 || ++s.tries >= kWalkTries) s.wasS0 = false;
            return rpm;
        }
        s.wasS0 = false;
        h.su = *std::min_element(s.s0Su.begin(), s.s0Su.end());
        it = holds.emplace(key, HeldAt{ std::move(h), s.at }).first;
    }
    it->second.at = s.at;
    s.away = true;
    s.wasS0 = false;
    if (feed.column(s.at).wet == Wet::Dry || feed.column(it->second.held.source).wet == Wet::Dry) {
        holds.erase(it);
        return rpm;
    }
    su = it->second.held.su;
    return it->second.held.rpm;
}

Feed S0Feed(Planetoid& body) {
    Feed f;
    f.column = [&body](Vector3 at) -> Column {
        s0spot::Sample s;
        if (s0world::Query(body, at, s))
            return s.surfM - s.bedM > kFeedDepthM ? Column{ Wet::Yes, Vector3Length(at) + s.surfM - s.heightM } : Column{ Wet::Dry };
        float surf = NAN, bed = 0;
        if (!s0world::FarLevel(body, at, surf, bed)) return {};
        if (surf - bed > kFeedDepthM) return { Wet::Yes, surf };
        // FarLevel's "not known" (a saved region still loading) is NaN with the bed at the asked height: not dry
        return { std::isnan(surf) && bed == Vector3Length(at) ? Wet::Unknown : Wet::Dry };
    };
    f.generated = [&body](Vector3 at) {
        const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
        if (!pf || pf->seaLevelRadius() <= 0.0f) return false;
        const Vector3 dir = Vector3Normalize(at);
        const int kind = pf->waterSourceAt(dir).kind; // rivers and lakes; a pond is finite
        return kind == 1 || kind == 2 || pf->elevation(dir) < -0.5f;
    };
    return f;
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

int Sample(Planetoid& body, const Plot& plot, Source& s, Vector3 camBody, bool near, int& su) {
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
    if (s0world::Owns(body)) { // (#6429)
        s0spot::Sample at;
        const bool inS0 = s0world::Query(body, s.at, at);
        const HeldKey key{ body.id, plot.id, s.part };
        const int out = HeldSample(key, s, inS0, s0world::NoWindow(body, s.at), rpm, su, S0Feed(body),
                                   Vector3Distance(s.at, camBody) < kHoldNearM);
        if (inS0 || holds.count(key)) return out;
    }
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

void RotationSources_Reset() { cache.clear(); holds.clear(); nearPending.clear(); lastSample = -1e9; }

void RotationSources_Edited(uint64_t body, Vector3 local, float radius, bool ground) {
    const float reach = radius + 1.5f; // the column beside, its diagonal too
    // The edit in a wheel's frame (x east, y north); false: the other side of the body
    auto offset = [&](Vector3 at, float& x, float& y) {
        const Frame f = FrameAt(at);
        const Vector3 p = Vector3Scale(Vector3Normalize(local), f.r);
        x = Vector3DotProduct(p, f.east);
        y = Vector3DotProduct(p, f.north);
        return Vector3DotProduct(p, f.up) > 0;
    };
    auto onPath = [&](const HeldAt& h) {
        // after a load and before the wheel's plot is sampled there is no frame yet: drop, to be safe
        if (Vector3LengthSqr(h.at) == 0.0f) return true;
        float x, y;
        if (offset(h.at, x, y))
            for (uint16_t c : h.held.cells)
                if (std::hypot(x - (float)CellI(c), y - (float)CellJ(c)) <= reach) return true;
        return false;
    };
    // Samples taken before the edit must not be held after it, nor ones taken before the flow has followed: a full new
    // minute of them first. With nothing held the path is unknown, so any ground edit the walk could reach counts. Water
    // moved does not then: a pump's every take would keep a wheel from ever holding.
    for (auto& [k, ps] : cache) {
        if (ps.body != body) continue;
        for (Source& s : ps.sources) {
            const auto h = holds.find({ body, ps.plot, s.part });
            float x, y;
            if (h != holds.end() ? !onPath(h->second)
                                 : !(ground && offset(s.at, x, y) && std::max(std::fabs(x), std::fabs(y)) <= kFeedWalkM + reach)) continue;
            s.s0Window.clear();
            s.s0Su.clear();
            s.wasS0 = false;
            s.settle = kFarWindow;
        }
    }
    for (auto it = holds.begin(); it != holds.end();)
        it = std::get<0>(it->first) == body && onPath(it->second) ? holds.erase(it) : std::next(it);
    if (ground)
        for (auto it = nearPending.begin(); it != nearPending.end();)
            it = std::get<0>(it->first) == body ? nearPending.erase(it) : std::next(it);
}

std::vector<std::string> RotationSources_SaveLines(uint64_t body) {
    std::vector<std::string> lines;
    for (const auto& [key, h] : holds) {
        if (std::get<0>(key) != body) continue;
        char head[192];
        snprintf(head, sizeof head, "w %u %d %d %d %.9g %.9g %.9g %.9g %.9g %.9g", std::get<1>(key), std::get<2>(key), h.held.rpm, h.held.su,
                 h.at.x, h.at.y, h.at.z, h.held.source.x, h.held.source.y, h.held.source.z);
        std::string line = head;
        for (uint16_t c : h.held.cells) line += " " + std::to_string(c);
        lines.push_back(std::move(line));
    }
    for (const auto& [k, ps] : cache) {
        if (ps.body != body) continue;
        for (const Source& s : ps.sources) {
            if (!s.wasS0 || s.settle != 0 || s.s0Window.empty() || s.s0Su.empty() || holds.count({ body, ps.plot, s.part })) continue;
            const int rpm = LowestRpm(s.s0Window);
            if (rpm == 0) continue;
            char head[64];
            snprintf(head, sizeof head, "n %u %d %d %d", ps.plot, s.part, rpm, *std::min_element(s.s0Su.begin(), s.s0Su.end()));
            lines.push_back(head);
        }
    }
    for (const auto& [key, p] : nearPending) {
        if (std::get<0>(key) != body) continue;
        char head[64];
        snprintf(head, sizeof head, "n %u %d %d %d", std::get<1>(key), std::get<2>(key), p.first, p.second);
        lines.push_back(head);
    }
    return lines;
}

void RotationSources_LoadLine(uint64_t body, uint32_t plot, int part, const std::vector<std::string>& w) {
    if (w.size() < 8) return;
    auto f = [&](size_t i) { return strtof(w[i].c_str(), nullptr); };
    HeldAt h;
    h.held.rpm = atoi(w[0].c_str());
    h.held.su = atoi(w[1].c_str());
    h.at = { f(2), f(3), f(4) };
    h.held.source = { f(5), f(6), f(7) };
    for (size_t i = 8; i < w.size(); ++i) h.held.cells.push_back((uint16_t)atoi(w[i].c_str()));
    holds[{ body, plot, part }] = std::move(h);
}

void RotationSources_LoadNearLine(uint64_t body, uint32_t plot, int part, const std::vector<std::string>& words) {
    if (words.size() < 2) return;
    nearPending[{ body, plot, part }] = { atoi(words[0].c_str()), atoi(words[1].c_str()) };
}
void RotationSources_SetWindOverride(bool on, float speed) { windOverride = on; windOverrideSpeed = speed; }

void RotationSources_Update(Scene& world) {
    if (Factory::Remote()) return; // (#6429) the host samples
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
            if (ps.version != pl->version) {
                if (ps.version != 0xFFFFFFFFu) { // (#6429) the plot changed (not its first sight, which may follow a load)
                    for (auto it = holds.begin(); it != holds.end();)
                        it = std::get<0>(it->first) == body->id && std::get<1>(it->first) == pl->id ? holds.erase(it) : std::next(it);
                    for (Source& s : ps.sources) { s.s0Window.clear(); s.s0Su.clear(); s.wasS0 = false; }
                    for (auto it = nearPending.begin(); it != nearPending.end();)
                        it = std::get<0>(it->first) == body->id && std::get<1>(it->first) == pl->id ? nearPending.erase(it) : std::next(it);
                }
                ps.body = body->id;
                ps.plot = pl->id;
                Rebuild(*pl, ps);
            }
            if (ps.sources.empty()) continue;
            const bool near = Vector3Distance(pl->toBody({ 0, 0, 0 }), camBody) < kNearMetres;
            for (Source& s : ps.sources) {
                int su = 0;
                const int rpm = Sample(*body, *pl, s, camBody, near, su);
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

// (#6429) A held reading: a fake channel along +i from the wheel (columns 0..20), banks dry, the generated water past it.
namespace {
struct FakeChannel {
    Vector3 at{ 0, 60000.0f, 0 };
    bool river = true, gone = false; // river: generated water at the far end; gone: the channel has run dry
    Feed feed() {
        Feed f;
        const auto ij = [this](Vector3 p) {
            const Frame fr = FrameAt(at);
            const Vector3 q = Vector3Scale(Vector3Normalize(p), fr.r);
            return std::pair<int, int>{ (int)std::lround(Vector3DotProduct(q, fr.east)), (int)std::lround(Vector3DotProduct(q, fr.north)) };
        };
        f.column = [this, ij](Vector3 p) -> Column {
            const auto [i, j] = ij(p);
            return !gone && j == 0 && i >= 0 && i <= 20 ? Column{ Wet::Yes, 60000.5f } : Column{ Wet::Dry };
        };
        f.generated = [this, ij](Vector3 p) { return river && ij(p).first >= 20; };
        return f;
    }
    // A wheel that S0 turned at 9 and 7 RPM, then left behind.
    int leave(Source& s, const HeldKey& key) {
        s.at = at;
        int su = 30;
        HeldSample(key, s, true, false, 9, su, feed());
        su = 20;
        HeldSample(key, s, true, false, 7, su, feed());
        return far(s, key, su);
    }
    int far(Source& s, const HeldKey& key, int& su) {
        su = 0;
        return HeldSample(key, s, false, true, 0, su, feed());
    }
};
}

TEST(RotationSources, AWheelOnAFedChannelKeepsItsSpeedFarAndEasesBack) {
    RotationSources_Reset();
    FakeChannel ch;
    Source s;
    const HeldKey key{ 7, 1, 0 };
    int su = 0;
    EXPECT_EQ(ch.leave(s, key), 7) << "the lowest in S0";
    EXPECT_EQ(ch.far(s, key, su), 7);
    EXPECT_EQ(su, 20);
    std::vector<int> back;
    for (int i = 0; i < 5; ++i) { su = 60; back.push_back(HeldSample(key, s, true, false, 15, su, ch.feed())); }
    EXPECT_EQ(back, (std::vector<int>{ 7, 9, 11, 13, 15 }));
}

TEST(RotationSources, AHeldReadingGoesWithADigInTheBankOrADryChannel) {
    RotationSources_Reset();
    FakeChannel ch;
    Source s;
    const HeldKey key{ 7, 1, 0 };
    int su = 0;
    ASSERT_EQ(ch.leave(s, key), 7);
    const Frame f = FrameAt(ch.at);
    RotationSources_Edited(7, CellPoint(f, 10, 8, f.r), 1.0f);
    EXPECT_EQ(ch.far(s, key, su), 7) << "a dig well away from the channel";
    RotationSources_Edited(7, CellPoint(f, 10, 1, f.r), 0.0f);
    EXPECT_EQ(ch.far(s, key, su), 0) << "the column beside the path";

    ASSERT_EQ(ch.leave(s, key), 7);
    ch.gone = true;
    EXPECT_EQ(ch.far(s, key, su), 0) << "dry";
}

TEST(RotationSources, APouredPondWithoutASourceIsNotHeld) {
    RotationSources_Reset();
    FakeChannel ch;
    ch.river = false;
    Source s;
    const HeldKey key{ 7, 1, 0 };
    EXPECT_EQ(ch.leave(s, key), 0);
    EXPECT_TRUE(RotationSources_SaveLines(7).empty());
}

// Just past the window some columns are not stored yet: the walk is tried again, for a while.
TEST(RotationSources, TheWalkIsTriedAgainWhileColumnsAreNotStoredYet) {
    for (const int late : { 3, kWalkTries }) {
        RotationSources_Reset();
        FakeChannel ch;
        Source s;
        const HeldKey key{ 7, 1, 0 };
        ch.gone = true; // nothing to walk yet
        EXPECT_EQ(ch.leave(s, key), 0);
        int su = 0;
        for (int i = 2; i < late; ++i) EXPECT_EQ(ch.far(s, key, su), 0);
        if (late < kWalkTries) ch.gone = false;
        else { EXPECT_EQ(ch.far(s, key, su), 0); ch.gone = false; }
        EXPECT_EQ(ch.far(s, key, su), late < kWalkTries ? 7 : 0) << late;
    }
}

// Blocks placed from another plot drop nothing: the error ends on return, when the live value takes over.
TEST(RotationSources, OnReturnTheLiveValueTakesOverFromAStaleHeldOne) {
    RotationSources_Reset();
    FakeChannel ch;
    Source s;
    const HeldKey key{ 7, 1, 0 };
    ASSERT_EQ(ch.leave(s, key), 7);
    int su = 0, rpm = 7;
    for (int i = 0; i < kFarWindow; ++i) { su = 0; rpm = HeldSample(key, s, true, false, 0, su, ch.feed()); }
    EXPECT_EQ(rpm, 0);
    EXPECT_EQ(su, 0);
    EXPECT_TRUE(RotationSources_SaveLines(7).empty()) << "nothing held any more";
}

// The window left, came back with the wheel at its edge (player far), left again; then a short visit while the flow came
// back up. None of those readings replaces the held one.
TEST(RotationSources, AWindowThatComesBackForAWhileLeavesTheHeldReading) {
    RotationSources_Reset();
    FakeChannel ch;
    Source s;
    const HeldKey key{ 7, 1, 0 };
    ASSERT_EQ(ch.leave(s, key), 7);
    int su = 0;
    for (int r : { -2, 0, 3 }) HeldSample(key, s, true, false, r, su, ch.feed(), false);
    EXPECT_EQ(ch.far(s, key, su), 7) << "readings at the window's edge";
    for (int r : { 0, 4, 9 }) HeldSample(key, s, true, false, r, su, ch.feed());
    EXPECT_EQ(ch.far(s, key, su), 7) << "a visit under a minute";
    for (int i = 0; i < kFarWindow; ++i) HeldSample(key, s, true, false, 12, su, ch.feed());
    EXPECT_EQ(ch.far(s, key, su), 12) << "a new steady minute";
}

// (#6429) A drain dug in the bank before anything was held: the old speed, and the speed before the flow drops, are not.
TEST(RotationSources, ADigBeforeAnythingIsHeldDropsTheSamples) {
    RotationSources_Reset();
    FakeChannel ch;
    PlotSources& ps = cache[0];
    ps.body = 7;
    ps.plot = 1;
    Source& s = ps.sources.emplace_back();
    s.part = 0;
    s.at = ch.at;
    const HeldKey key{ 7, 1, 0 };
    const Frame f = FrameAt(ch.at);
    int su = 0;
    auto near = [&](int n) { for (int i = 0; i < n; ++i) HeldSample(key, s, true, false, 9, su, ch.feed()); };
    for (const float m : { 1.0f, 100.0f }) { // beside the wheel, and far along the walk
        s.settle = 0;
        near(2);
        RotationSources_Edited(7, CellPoint(f, 10, (int)m, f.r), 0.0f, true);
        EXPECT_EQ(ch.far(s, key, su), 0) << "samples from before the dig, " << m;
        near(2);
        EXPECT_EQ(ch.far(s, key, su), 0) << "the flow has not dropped yet, " << m;
    }
    near(kFarWindow);
    EXPECT_EQ(ch.far(s, key, su), 9) << "a new minute";
    RotationSources_Reset();
    Source& pumped = cache[0].sources.emplace_back();
    cache[0].body = 7;
    pumped.at = ch.at;
    HeldSample(key, pumped, true, false, 9, su, ch.feed());
    RotationSources_Edited(7, CellPoint(f, 10, 8, f.r), 0.0f); // a pump elsewhere
    EXPECT_EQ(ch.far(pumped, key, su), 9) << "water moved with nothing held";
}

TEST(RotationSources, AHeldReadingIsDroppedByAGroundEditOnItsPathAndNotHeldAgain) {
    RotationSources_Reset();
    FakeChannel ch;
    PlotSources& ps = cache[0];
    ps.body = 7;
    ps.plot = 1;
    Source& s = ps.sources.emplace_back();
    s.part = 0;
    s.at = ch.at;
    const HeldKey key{ 7, 1, 0 };
    ASSERT_EQ(ch.leave(s, key), 7);
    const Frame f = FrameAt(ch.at);
    RotationSources_Edited(7, CellPoint(f, 10, 1, f.r), 0.0f, true); // ground edit on the walked path
    int su = 0;
    for (int i = 0; i < 2; ++i) HeldSample(key, s, true, false, 9, su, ch.feed()); // a brief visit
    EXPECT_EQ(ch.far(s, key, su), 0) << "the pre-edit reading must not be held again";
    EXPECT_TRUE(RotationSources_SaveLines(7).empty());
}

TEST(RotationSources, NearSamplesSurviveASaveAndALoad) {
    RotationSources_Reset();
    FakeChannel ch;
    PlotSources& ps = cache[0];
    ps.body = 7;
    ps.plot = 1;
    Source& s = ps.sources.emplace_back();
    s.part = 0;
    s.at = ch.at;
    const HeldKey key{ 7, 1, 0 };
    int su = 30;
    HeldSample(key, s, true, false, 9, su, ch.feed());
    su = 20;
    HeldSample(key, s, true, false, 7, su, ch.feed());
    auto roundTrip = [&] {
        FILE* f = tmpfile();
        EXPECT_NE(f, nullptr);
        if (!f) return;
        Factory::Save(f, 7);
        RotationSources_Reset();
        rewind(f);
        Factory::Load(f, 7);
        fclose(f);
    };
    roundTrip();
    roundTrip(); // a second save before any sample keeps them too
    Source a; // a fresh sample cache, as after a load
    a.at = ch.at;
    EXPECT_EQ(ch.far(a, key, su), 7);
    EXPECT_EQ(su, 20);
    // A ground edit after the load drops the restored samples.
    RotationSources_Reset();
    PlotSources& ps2 = cache[0];
    ps2.body = 7;
    ps2.plot = 1;
    Source& s2 = ps2.sources.emplace_back();
    s2.part = 0;
    s2.at = ch.at;
    su = 30;
    HeldSample(key, s2, true, false, 9, su, ch.feed());
    su = 20;
    HeldSample(key, s2, true, false, 7, su, ch.feed());
    roundTrip();
    const Frame f = FrameAt(ch.at);
    RotationSources_Edited(7, CellPoint(f, 10, 1, f.r), 0.0f, true);
    Source b;
    b.at = ch.at;
    int su2 = 0;
    EXPECT_EQ(ch.far(b, key, su2), 0);
}

TEST(RotationSources, AHeldReadingSurvivesASaveAndALoad) {
    RotationSources_Reset();
    FakeChannel ch;
    Source s;
    const HeldKey key{ 7, 1, 0 };
    ASSERT_EQ(ch.leave(s, key), 7);
    FILE* f = tmpfile();
    ASSERT_NE(f, nullptr);
    Factory::Save(f, 7);
    RotationSources_Reset();
    rewind(f);
    Factory::Load(f, 7);
    fclose(f);
    Source loaded; // a fresh sample cache, as after a load
    loaded.at = ch.at;
    int su = 0;
    EXPECT_EQ(ch.far(loaded, key, su), 7);
    EXPECT_EQ(su, 20);
    const Frame fr = FrameAt(ch.at);
    RotationSources_Edited(7, CellPoint(fr, 10, 1, fr.r), 0.0f);
    EXPECT_EQ(ch.far(loaded, key, su), 0) << "the walked columns came back too";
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
