// world/s0-edits (#5863): terrain edits reach S0 water. With RAYLIBGAME_WATER_S0_SPOT=1 (and _S0=1) a trench dug from the lake into its
// north bank fills, and a dam filled in across the river above the fall holds the river back. Edits go through
// ApplyTerrainEdits, the game's own path. The trench and the dam are sent by the scenario itself, to time the call; the
// last step digs a tunnel 13 m down and leaves the send to the game loop's s0spot::Frame.
#include "scenario.h"
#include "s0spot.h"
#include "s0terrain.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <memory>
#include <string>
#include <thread>
#include <vector>

namespace {

constexpr int kHalf = 64;                       // box columns from the corner to the middle
constexpr int kTrenchI = 62, kTrenchJ = 88;     // box (-2, 24): 6 m into the lake's north bank
constexpr int kDamX = 40;                       // box m east of the middle: the river above the fall

struct State {
    s0terrain::Spot sp;
    int64_t tick = 0;
    double upstreamM3 = 0;
    int64_t tunnelBed = 0;
    int tunnelI = 0, tunnelJ = 0;
};

// water east of the dam, m^3
double Upstream(const s0spot::Spot& spot) {
    int64_t um = 0;
    for (int j = 0; j < s0terrain::kNy; ++j)
        for (int i = kHalf + kDamX + 4; i < s0terrain::kNx; ++i) um += spot.water().columnWaterUm(i, j);
    return (double)um * 1e-6;
}

// Sends what the last strokes noted, a call a tick as Frame does, at the game's 25 ms a tick, and times each call.
void Send(ScenarioCtx& c, const char* what) {
    s0spot::Spot& spot = const_cast<s0spot::Spot&>(*s0spot::Active());
    const int64_t from = spot.water().tickNo();
    int changed = 0, columns = 0;
    int64_t lost = 0, kept = 0, ticks = -1; // kept: the calls' change of the total, the ticks' flows left out
    double worstMs = 0, waitMs = 0, setMs = 0;
    for (;;) {
        const int64_t had = spot.water().totalUm();
        const auto t0 = std::chrono::steady_clock::now(); // wall-clock: timing metric
        const swe::ColumnsDone done = s0spot::SendEditedColumns(*c.body);
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); // wall-clock: timing metric
        worstMs = std::max(worstMs, ms);
        changed += done.changed;
        lost += done.lostUm;
        kept += spot.water().totalUm() - had;
        if (s0spot::WaitingColumns() == 0) {
            const s0spot::SendStats st = s0spot::LastSend();
            columns = st.columns;
            waitMs = st.waitMs;
            setMs = st.setMs;
            ticks = spot.water().tickNo() - from;
            break;
        }
        std::this_thread::sleep_until(t0 + std::chrono::milliseconds(25)); // wall-clock: the jobs get a tick's real time
        spot.Tick();
    }
    c.metric((std::string(what) + ": columns changed").c_str(), changed, "");
    c.metric((std::string(what) + ": columns sent").c_str(), columns, "");
    c.metric((std::string(what) + ": ticks from edit to water").c_str(), (double)ticks, "");
    c.metric((std::string(what) + ": worst call").c_str(), worstMs, "ms");
    c.metric((std::string(what) + ": send's wait for the scan").c_str(), waitMs, "ms");
    c.metric((std::string(what) + ": send's SetColumns").c_str(), setMs, "ms");
    c.check((std::string(what) + " reaches the water within 10 ticks").c_str(), ticks >= 0 && ticks <= 10, std::to_string(ticks));
    c.check((std::string(what) + " changes columns").c_str(), changed > 0);
    c.check((std::string(what) + " keeps the water").c_str(), kept == -lost, std::to_string(kept));
}

} // namespace

SCENARIO("world/s0-edits") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_WATER_S0_SPOT", "1" } };
    s.timeout = 600.0;
    s.record = false;
    auto st = std::make_shared<State>();
    s.step("10 s of S0", 200.0, [](ScenarioCtx&) {
        const s0spot::Spot* spot = s0spot::Active();
        return spot && spot->snapshot().tick >= 400;
    });
    s.step("dig a trench from the lake", 60.0, [st](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        std::string why;
        if (!c.check("the spot builds", s0terrain::Build(f, c.body->edits.get(), st->sp, &why), why)) return true;
        const s0spot::Spot& spot = *s0spot::Active();

        // unedited columns, scanned as an edit would, are the ones the box was built from
        std::vector<swe::ColumnRock> all;
        const auto t0 = std::chrono::steady_clock::now(); // wall-clock: timing metric
        for (int j = 0; j < s0terrain::kNy; ++j)
            for (int i = 0; i < s0terrain::kNx; ++i)
                all.push_back({ i, j, s0terrain::ScanColumn(f, c.body->edits.get(), spot.ColumnDir(i, j), st->sp.floorM, st->sp.nz) });
        c.metric("scan of a column", std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count() / (double)all.size(), "us"); // wall-clock: timing metric
        const swe::ColumnsDone same = s0spot::SetColumns(*c.body, swe::RockOf::Ground, all);
        c.check("unedited ground changes nothing", same.changed == 0, std::to_string(same.changed));

        const s0snap::Column& was = spot.snapshot().at(kTrenchI, kTrenchJ);
        c.check("the bank is dry", !(was.depthM > 0.0f), std::to_string(was.depthM));
        std::vector<TerrainEdit> dig;
        for (float y = 12.0f; y <= 28.0f; y += 2.0f)
            for (float up = -1.5f; up <= 6.5f; up += 2.0f) {
                TerrainEdit e{};
                e.center = Vector3Scale(s0terrain::DirAt(-2.0f, y, f.radius), f.radius + s0terrain::kLakeLevelM + up);
                e.radius = 2.5f;
                e.carve = true;
                dig.push_back(e);
            }
        ApplyTerrainEdits(*c.body, dig.data(), dig.size());
        Send(c, "trench");
        st->tick = spot.water().tickNo();
        return true;
    });
    s.step("the trench fills", 200.0, [st](ScenarioCtx& c) {
        const s0spot::Spot& spot = *s0spot::Active();
        if (spot.water().tickNo() < st->tick + 600) return false;
        const s0snap::Column& col = spot.snapshot().at(kTrenchI, kTrenchJ);
        c.metric("trench depth after 15 s", col.depthM, "m");
        c.check("water stands in the trench", col.depthM > 0.3f, std::to_string(col.depthM));
        return true;
    });
    s.step("fill a dam across the river", 60.0, [st](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const s0spot::Spot& spot = *s0spot::Active();
        std::vector<TerrainEdit> dam;
        const int64_t wasBed = spot.water().bedUm(kHalf + kDamX, kHalf);
        for (int j = -16; j <= 16; j += 2) {
            const float ground = st->sp.floorM + (float)st->sp.bedUm[(size_t)(kHalf + j) * s0terrain::kNx + kHalf + kDamX] * 1e-6f;
            for (float up = 0.0f; up <= 4.0f; up += 2.0f) {
                TerrainEdit e{};
                e.center = Vector3Scale(s0terrain::DirAt((float)kDamX, (float)j, f.radius), f.radius + ground + up);
                e.radius = 2.5f;
                e.fill = true;
                dam.push_back(e);
            }
        }
        st->upstreamM3 = Upstream(spot);
        ApplyTerrainEdits(*c.body, dam.data(), dam.size());
        Send(c, "dam");
        c.check("the river's bed rose", spot.water().bedUm(kHalf + kDamX, kHalf) > wasBed + 2000000,
                std::to_string(spot.water().bedUm(kHalf + kDamX, kHalf) - wasBed));
        st->tick = spot.water().tickNo();
        return true;
    });
    s.step("the river backs up", 200.0, [st](ScenarioCtx& c) {
        const s0spot::Spot& spot = *s0spot::Active();
        if (spot.water().tickNo() < st->tick + 600) return false;
        const double now = Upstream(spot);
        c.metric("water above the dam before", st->upstreamM3, "m3");
        c.metric("water above the dam 15 s after", now, "m3");
        c.check("the dam holds the river back", now > st->upstreamM3 + 15.0, std::to_string(now - st->upstreamM3));
        c.check("exact mass", spot.water().massErrorUm() == 0, std::to_string(spot.water().massErrorUm()));
        return true;
    });
    s.step("dig a tunnel far underground", 60.0, [st](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const s0spot::Spot& spot = *s0spot::Active();
        int i = 8, j = 8; // under the highest ground: the box is only 32 m tall
        for (int y = 8; y < s0terrain::kNy - 8; ++y)
            for (int x = 8; x < s0terrain::kNx - 8; ++x)
                if (spot.water().bedUm(x, y) > spot.water().bedUm(i, j)) { i = x; j = y; }
        st->tunnelI = i;
        st->tunnelJ = j;
        const float ground = st->sp.floorM + (float)spot.water().bedUm(i, j) * 1e-6f;
        c.metric("ground over the box floor at the tunnel", ground - st->sp.floorM, "m");
        TerrainEdit e{};
        e.center = Vector3Scale(spot.ColumnDir(i, j), f.radius + ground - 13.0f);
        e.radius = 2.5f;
        e.carve = true;
        st->tunnelBed = spot.water().bedUm(i, j);
        st->tick = spot.water().tickNo();
        ApplyTerrainEdits(*c.body, &e, 1);
        return true;
    });
    s.step("Frame sends the tunnel", 100.0, [st](ScenarioCtx& c) {
        const s0spot::Spot& spot = *s0spot::Active();
        if (spot.water().tickNo() < st->tick + 40) return false;
        const int64_t now = spot.water().bedUm(st->tunnelI, st->tunnelJ);
        c.check("a tunnel 13 m down reaches the water", now < st->tunnelBed - 8000000, std::to_string(now - st->tunnelBed));
        return true;
    });
}
