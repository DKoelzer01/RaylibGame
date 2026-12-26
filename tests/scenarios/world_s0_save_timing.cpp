// (#6244) measurement only (tmp branch, not for merge): 5 saves of one large case - an S0 window on a 30-80 m river
// and a base of plots and machines beside it. S0T_OFF=1: the same case with the old water.
#include "scenario.h"
#include "belttool.h"
#include "buildtool.h"
#include "conduit.h"
#include "factory.h"
#include "plots.h"
#include "rivers.h"
#include "s0save.h"
#include "s0terrain.h"
#include "s0world.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>

namespace {

struct State {
    Vector3 dir{};
    bool off = false;
    int saves = 0;
    double next = 0.0;
} S;

std::string Load() {
    std::ifstream in("/proc/loadavg");
    std::string a, b, c;
    in >> a >> b >> c;
    return a + " " + b + " " + c;
}

// body-local, x m east of the river spot and z m over the ground there
Vector3 At(ScenarioCtx& c, float x, float z) {
    Vector3 east = Vector3Normalize(Vector3CrossProduct(S.dir, { 0.0f, 0.0f, 1.0f }));
    const Vector3 d = Vector3Normalize(Vector3Add(S.dir, Vector3Scale(east, x / c.field->radius)));
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + z);
}

void Look(ScenarioCtx& c) { c.camera(At(c, 0.0f, 10.0f), At(c, 70.0f, 0.0f), S.dir); }

bool Pick(ScenarioCtx& c, Vector3 from, float lo, float hi) {
    const Vector3 at = Vector3Scale(from, c.field->radius);
    float best = 1e30f, width = 0.0f;
    c.field->rivers()->forEachLink([&](const RiverNetwork::Link& l) {
        const float w = 0.5f * (l.wa + l.wb);
        const Vector3 mid = Vector3Scale(Vector3Add(l.a, l.b), 0.5f);
        const float d = Vector3Distance(mid, at);
        if (l.inLake || w < lo || w > hi || d >= best) return;
        best = d;
        S.dir = Vector3Normalize(mid);
        width = w;
    });
    printf("S0T spot: river link %.0f m from DirAt(0,0), width %.1f m\n", best, width);
    return best < 1e29f;
}

int BuildBase(ScenarioCtx& c) {
    if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
    Vector3 east = Vector3Normalize(Vector3CrossProduct(S.dir, { 0.0f, 0.0f, 1.0f }));
    Vector3 north = Vector3Normalize(Vector3CrossProduct(east, S.dir));
    int placed = 0, plots = 0;
    for (int gx = 0; gx < 6; ++gx)
        for (int gz = 0; gz < 6; ++gz) {
            const Vector3 d = Vector3Normalize(Vector3Add(S.dir, Vector3Add(Vector3Scale(east, (60.0f + 12.0f * gx) / c.field->radius),
                                                                           Vector3Scale(north, 12.0f * gz / c.field->radius))));
            Plot* plot = c.body->plots->plotFor(Vector3Scale(d, c.field->radius + c.field->elevation(d) + 1.0f), 0.0f, true);
            if (!plot) continue;
            ++plots;
            auto put = [&](PartType t, int x, int y, int z) { placed += BuildTool_Place(*c.body, *plot, { t, { x, y, z }, 0 }, false); };
            put(PartType::Chest, 0, 0, 0);
            put(PartType::Chest, 8, 0, 4);
            put(PartType::Furnace, 0, 0, 8);
            put(PartType::Macerator, 4, 0, 8);
            put(PartType::Generator, 8, 0, 8);
            put(PartType::Battery, 12, 0, 8);
            for (int x = 0; x < 20; ++x)
                for (int y = 0; y < 3; ++y) put(PartType::Cube, x, y, 14);
            const int from = plot->partAt({ 0, 0, 0 }), to = plot->partAt({ 8, 0, 4 });
            int xa = 0, xb = 8;
            while (plot->partAt({ xa + 1, 0, 0 }) == from) ++xa;
            while (xb > 0 && plot->partAt({ xb - 1, 0, 4 }) == to) --xb;
            ConduitRun tube; tube.kind = ConduitKind::Tube; tube.size = kTubeWidth; tube.material = kTubeMaterial;
            tube.points = { { xa * 8 + 6, 0, 4 }, { 40, 0, 4 }, { 40, 0, 36 }, { xb * 8, 0, 36 } };
            plot->addRun(tube);
        }
    Factory::Sync(c.world);
    printf("S0T base: %d plots, %d parts placed\n", plots, placed);
    return placed;
}

} // namespace

SCENARIO("world/s0-save-timing") {
    s.tags = { "world", "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.args = { "--day" };
    s.timeout = 1500.0;
    s.record = false;
    s.step("setting and spot", 120.0, [](ScenarioCtx& c) {
        if (!WorldIdle() || c.t < 1.0) return false;
        S = State{};
        S.off = std::getenv("S0T_OFF") != nullptr;
        { std::error_code gone; std::filesystem::remove_all(std::string(WorldSavePath()) + ".backups", gone); } // each run starts with none
        terrainTool.creative = true;
        s0world::StartWorldSetting(false, !S.off);
        printf("S0T setting: S0 %s, load %s\n", s0world::Enabled() ? "on" : "off", Load().c_str());
        if (!c.check("a river network", c.field->rivers() != nullptr)) return true;
        if (!c.check("a 30-80 m river", Pick(c, s0terrain::DirAt(0.0f, 0.0f, c.field->radius), 30.0f, 80.0f))) return true;
        Look(c);
        return true;
    });
    s.step("window and ground", 900.0, [](ScenarioCtx& c) {
        Look(c);
        c.waitingForWall("the ground and the S0 window");
        if (c.t < 30.0 || !WorldIdle()) return false;
        if (!S.off) {
            const s0world::World* w = s0world::Active();
            if (!w || !w->view().now || w->view().now->tick < 200) return false;
            printf("S0T window: tick %lld, regions %d\n", (long long)w->view().now->tick, w->regions());
        }
        return true;
    });
    s.step("base", 60.0, [](ScenarioCtx& c) {
        Look(c);
        c.check("base placed", BuildBase(c) > 36 * 30);
        return true;
    });
    s.step("stock the chests", 60.0, [](ScenarioCtx& c) {
        Look(c);
        if (c.t < 2.0) return false;
        Factory::Sync(c.world);
        for (auto& plot : c.body->plots->plots) {
            const int from = plot->partAt({ 0, 0, 0 });
            if (from >= 0) Factory::Insert(c.body->id, plot->id, from, "stone", 64);
        }
        Factory::WaitTicks(30);
        Factory::Sync(c.world);
        return true;
    });
    s.step("five saves", 200.0, [](ScenarioCtx& c) {
        Look(c);
        if (c.t < 3.0 || c.t < S.next) return false;
        const auto t0 = std::chrono::steady_clock::now();
        const bool ok = SaveWorld(c.world);
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        ++S.saves;
        std::error_code ec;
        const auto world = std::filesystem::file_size(WorldSavePath(), ec);
        const long long side = FileExists(s0save::PathFor(WorldSavePath()).c_str())
                                   ? (long long)std::filesystem::file_size(s0save::PathFor(WorldSavePath()), ec) : -1;
        printf("S0T save %d: %.2f ms, world file %lld B, .s0 %lld B, load %s\n", S.saves, ms, (long long)world, side, Load().c_str());
        fflush(stdout);
        c.check("the save", ok);
        S.next = c.t + 1.0;
        return S.saves >= 5;
    });
    s.step("restore", 10.0, [](ScenarioCtx& c) {
        s0world::Reset();
        s0world::SetWorldSetting(false);
        return true;
    });
}
