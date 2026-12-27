// world/s0-sea (#4176): S0's ground source at a river mouth of the seed 42 home planet. The sea (generated ground under
// sea level) holds water up to sea level, a window over the mouth answers "under water" below it, and the sea stays at
// sea level while the window ticks. Field queries and the sim only: no chunks needed.
#include "scenario.h"
#include "rivers.h"
#include "s0terrain.h"
#include "s0world.h"
#include "voxel.h"
#include "bodies.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

namespace {

constexpr int kRegion = 512, kWindow = 192, kLayers = 48;
constexpr float kFloorM = -30.0f; // m over sea level
// (#6417) How near its sea level the window's surface stands. Within the mouth's reach (the river's width round the mouth)
// the river is still running into the sea and stands over it (measured 0.104 m on seed 42 after 30 s), so the limit there is
// wider; beyond it, 0.10 m.
constexpr float kSeaTolM = 0.10f, kMouthTolM = 0.15f;

// s0terrain's columns on the region's axes, with the river facts the window's edges read.
struct MouthSource : s0sites::ColumnSource {
    const PlanetField* field;
    s0terrain::Frame frame;
    MouthSource(const PlanetField* f, const s0world::Anchor& a) : field(f) { frame.up = a.up; frame.east = a.east; frame.north = a.north; }
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        constexpr int n = s0sites::kChunk;
        s0terrain::Rect r;
        r.frame = frame;
        r.i0 = cx * n - kRegion / 2; r.j0 = cy * n - kRegion / 2; r.nx = r.ny = n;
        r.floorM = kFloorM; r.nz = kLayers;
        s0terrain::Table t;
        std::string why;
        if (!s0terrain::SampleGround(*field, nullptr, r, t, &why)) return;
        for (int q = 0; q < n * n; ++q) {
            s0sites::Column& c = out[q];
            c = {};
            c.bedUm = t.bedUm[q];
            c.depthUm = t.riverUm[q] + t.lakeUm[q];
            const s0terrain::RiverColumn& rc = t.river[q];
            if (t.lakeUm[q] || rc.widthM <= 0.0f) continue;
            c.flow = std::fabs(rc.east) >= std::fabs(rc.north) ? (rc.east > 0.0f ? s0sites::Flow::East : s0sites::Flow::West)
                                                              : (rc.north > 0.0f ? s0sites::Flow::North : s0sites::Flow::South);
            c.widthMm = (int32_t)std::lround(1000.0f * rc.widthM);
            c.carvedUm = (int32_t)std::lround(1e6f * rc.depthM);
            c.slopeE6 = (int32_t)std::lround(1e6f * rc.slope);
        }
    }
};

} // namespace

SCENARIO("world/s0-sea") {
    s.tags = { "world", "water", "terrain" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 900.0;
    s.record = false;
    s.step("river mouth", 600.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const float R = f.radius;
        const RiverNetwork* net = f.rivers();
        if (!c.check("a river network", net != nullptr)) return true;

        // A river mouth: the widest river link that comes down to the sea's level with sea ground just past its end.
        Vector3 mouth{};
        float width = 0.0f, lowest = 1e9f;
        net->forEachLink([&](const RiverNetwork::Link& l) {
            lowest = std::min(lowest, l.lb);
            if (l.inLake || l.lb > 0.5f || l.wb <= width) return;
            const Vector3 end = Vector3Normalize(l.b);
            const Vector3 past = Vector3Normalize(Vector3Add(l.b, Vector3Scale(Vector3Normalize(Vector3Subtract(l.b, l.a)), 40.0f)));
            if (f.elevation(past, 0.0f) > -1.0f) return;
            mouth = end;
            width = l.wb;
        });
        if (!c.check("a river runs into the sea", width > 0.0f, "lowest link end " + std::to_string(lowest) + " m")) return true;
        c.note("mouth: width " + std::to_string(width) + " m, ground " + std::to_string(f.elevation(mouth, 0.0f)));

        const s0world::Anchor anchor = s0world::AnchorAt(Vector3Scale(mouth, R), R);
        s0terrain::Rect r;
        r.frame.up = anchor.up; r.frame.east = anchor.east; r.frame.north = anchor.north;
        r.i0 = r.j0 = -kWindow / 2; r.nx = r.ny = kWindow;
        r.floorM = kFloorM; r.nz = kLayers;
        s0terrain::Table t;
        std::string why;
        if (!c.check("the mouth samples", s0terrain::SampleGround(f, nullptr, r, t, &why), why)) return true;

        // The sea: columns with no river, lake or pond source whose generated ground and bed are over 1 m under sea level.
        std::vector<char> sea((size_t)kWindow * kWindow, 0);
        int count = 0, shortOf = 0, river = 0, land = 0, landWet = 0;
        for (int j = 0; j < kWindow; ++j)
            for (int i = 0; i < kWindow; ++i) {
                const size_t q = (size_t)j * kWindow + i;
                const float bed = kFloorM + (float)((double)t.bedUm[q] * 1e-6);
                river += t.riverUm[q] > 0;
                if (f.elevation(t.columnDir(i, j, R), 0.0f) >= 0.0f && !f.waterSourceAt(t.columnDir(i, j, R)).kind) {
                    ++land;
                    landWet += t.lakeUm[q] != 0;
                }
                if (bed > -1.0f || f.elevation(t.columnDir(i, j, R), 0.0f) > -1.0f || f.waterSourceAt(t.columnDir(i, j, R)).kind) continue;
                sea[q] = 1;
                ++count;
                shortOf += bed + (float)((double)(t.riverUm[q] + t.lakeUm[q]) * 1e-6) < -0.05f;
            }
        c.metric("sea columns", (float)count);
        c.metric("river columns", (float)river);
        c.check("the rectangle has sea", count > 100, std::to_string(count));
        c.check("every sea column holds water up to sea level", shortOf == 0, std::to_string(shortOf) + " of " + std::to_string(count) + " short");

        c.check("dry land stays dry", land > 100 && landWet == 0, std::to_string(landWet) + " wet of " + std::to_string(land));

        // The window over it.
        const PlanetField* field = c.field;
        s0world::World w([field](const Planetoid&, const s0world::Anchor& a) -> s0world::Job {
            return [field, a](s0world::Region& out, std::string&) {
                out.source = std::make_shared<MouthSource>(field, a);
                out.cfg.regionNx = out.cfg.regionNy = kRegion;
                out.cfg.layers = kLayers;
                out.cfg.window = kWindow;
                out.floorRadius = a.radius + kFloorM;
                return true;
            };
        });
        const Vector3 player = Vector3Scale(mouth, R + 2.0f);
        // The sea columns as the window answers them, 0.5 m under sea level: answered dry, and the most its surface is off.
        auto ask = [&, width](const char* when) {
            int answered = 0, dry = 0;
            float off = 0.0f, mouthOff = 0.0f; // m, beyond the mouth's reach and within it
            for (int j = 2; j < kWindow - 2; j += 3)
                for (int i = 2; i < kWindow - 2; i += 3) {
                    if (!sea[(size_t)j * kWindow + i]) continue;
                    s0spot::Sample sm;
                    if (!w.Query(*c.body, Vector3Scale(t.columnDir(i, j, R), R - 0.5f), sm)) continue;
                    ++answered;
                    if (!sm.underwater) ++dry;
                    else {
                        float& most = std::hypot((float)(i - kWindow / 2), (float)(j - kWindow / 2)) > width ? off : mouthOff;
                        most = std::max(most, std::fabs(sm.surfM + kFloorM));
                    }
                }
            c.metric(std::string("sea columns answered by the window, ") + when, (float)answered);
            c.metric(std::string("sea surface off sea level, ") + when, off, "m");
            c.metric(std::string("sea surface off sea level at the mouth, ") + when, mouthOff, "m");
            c.check(std::string("the window answers the sea and no sea column dry, ") + when, answered > 0 && dry == 0,
                    std::to_string(dry) + " dry of " + std::to_string(answered));
            c.check(std::string("the sea stands at sea level, ") + when, off < kSeaTolM, std::to_string(off) + " m");
            c.check(std::string("the sea at the river's mouth stands near sea level, ") + when, mouthOff < kMouthTolM,
                    std::to_string(mouthOff) + " m");
        };
        w.Step(*c.body, player, 0.025);
        w.Step(*c.body, player, 0.025);
        ask("at the start");
        for (int k = 0; k < 1200; ++k) w.Step(*c.body, player, 0.025); // 30 s
        ask("after 30 s");
        if (const s0sites::Site* site = w.site()) c.metric("window inflow", (float)((double)site->sourceRateMm3s() * 1e-9), "m3/s");
        return true;
    });
}
