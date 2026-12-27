// determinism/state-hash-s0-t<N> (#5854): determinism/state-hash's water part on S0 and a planet world. A pit is carved
// beside the player and 10 m^3 poured over it and over the natural ground; S0's water and the terrain edits are hashed
// against goldens while the water runs and again later. The three scenarios differ only in the job pool's size (1, 4, 16
// workers) and all three check the same golden lines ("determinism/state-hash-s0" in golden_hashes.txt): any run or thread
// count that differs fails.
// Commands go in at fixed window ticks, not at times: frames are a fixed 1/60 s (at most one 25 ms tick each) and every
// frame waits for its step, so each tick number is seen. "S0 only": the old water is off.
// (#5854) The goldens are compared on seed 42 only. On other seeds a single run compares no hashes (it only prints
// HASHLINEs): tools/state_hash_s0_compare.py runs the three and fails if they differ.
// RAYLIBGAME_STATE_HASH_BREAK=1 pours 1 ml more in the last pour: on seed 42 the S0 water hashes must then fail; on another
// seed the driver's comparison must, with it set for one of the three (--break N).
#include "scenario.h"
#include "envflag.h"
#include "jobsystem.h"
#include "player.h"
#include "s0_water_helper.h"
#include "s0sites.h"
#include "s0world.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <string>

JobSystem& WorldJobs(); // world.cpp: the pool S0 runs on

namespace {

constexpr int64_t kDigTick = 200;     // 5 s of the window's ticks: the step sees it from its first
constexpr int64_t kPourTick = 240;   // the dig is in the water 10 ticks after the stroke
constexpr int kPours = 40;            // 0.25 m^3 each, one every kPourEvery ticks, turn about into the pit and north of it
constexpr int64_t kPourEvery = 4;
constexpr int64_t kEarlyTick = 480;  // the water still runs
constexpr int64_t kLateTick = 1200;

struct State {
    int64_t next = kDigTick; // the window tick the next action is at
    int pours = 0, originX = 0, originY = 0;
    float R = 0.0f;
    Vector3 pit{}, open{}; // body-local directions
} S;

int64_t Tick() {
    s0world::Wait();
    const s0world::World* w = s0world::Active();
    const s0sites::Site* site = w ? w->site() : nullptr;
    return site && site->window() ? (int64_t)site->window()->tickNo() : -1;
}

// (#5854) The goldens belong to this seed. On another one, the pass is that t1, t4 and t16 print the same HASHLINEs: they are
// separate processes and nothing in the runner compares them; tools/state_hash_s0_compare.py does.
constexpr unsigned kGoldenSeed = 42;

void HashNow(ScenarioCtx& c, const char* label) {
    if (worldGen.lastSeed == kGoldenSeed) {
        c.hashState(label, { "s0water", "edits" });
        return;
    }
    uint64_t water = 14695981039346656037ull, edits = water; // FNV-1a
    const auto mix = [](uint64_t& h, const void* data, size_t size) {
        for (size_t i = 0; i < size; ++i) h = (h ^ static_cast<const uint8_t*>(data)[i]) * 1099511628211ull;
    };
    int64_t um = 0;
    s0world::ForSave([&](uint64_t, s0sites::Site& site) {
        const swe::Hybrid* w = site.window();
        if (!w) return;
        const uint64_t part[] = { site.savedHash(), w->stateHash(), (uint64_t)site.originX(), (uint64_t)site.originY(),
                                  (uint64_t)w->tickNo(), (uint64_t)site.totalUm() };
        mix(water, part, sizeof part);
        um += site.totalUm();
    });
    const int64_t held = s0world::Active()->heldUm();
    mix(water, &held, sizeof held);
    for (const TerrainDeltas::Key r : Regions_List(*c.body->edits)) {
        const std::vector<uint8_t> bytes = Region_Encode(*c.body->edits, r);
        mix(edits, &r, sizeof r);
        mix(edits, bytes.data(), bytes.size());
    }
    c.check(std::string("hash ") + label + " s0water covers S0 water", um > 0, std::to_string(um) + " um");
    c.note(TextFormat("HASHLINE seed %u %s s0water %016llx edits %016llx", worldGen.lastSeed, label,
                      (unsigned long long)water, (unsigned long long)edits));
}

bool Run(ScenarioCtx& c, unsigned threads) {
    gFixedFrameTime = 1.0f / 60.0f;
    const int64_t tick = Tick();
    c.waitingForWall(TextFormat("S0 window tick %lld of %lld", (long long)tick, (long long)S.next));
    { // DIAG (#6576), throwaway: where the player is while the ticks run up to the dig
        static int64_t lastTick = -2; static int frames = 0;
        ++frames;
        if (c.body && tick <= kDigTick && (tick < 0 ? frames % 600 == 1 : tick / 20 != lastTick / 20 || tick == kDigTick)) {
            lastTick = tick;
            const Vector3 l = c.body->toLocalOf(player.position, c.world.renderOrigin);
            const Vector3 h = Vector3Normalize(l);
            printf("DIAG tick %lld frame %d local %.4f %.4f %.4f dir %.9f %.9f %.9f grounded %d inWater %d vel %.3f\n", (long long)tick, frames,
                   l.x, l.y, l.z, h.x, h.y, h.z, player.grounded, player.inWater, Vector3Length(player.velocity));
        }
    }
    if (tick < 0 || tick < S.next) return false;
    if (tick != S.next) return !c.check("the action's tick was not skipped", false, TextFormat("tick %lld, wanted %lld", (long long)tick, (long long)S.next));
    const s0sites::Site& site = *s0world::Active()->site();
    if (tick == kDigTick) {
        c.check("the job pool has the workers asked for", WorldJobs().threadCount() == threads,
                TextFormat("%u workers, asked %u", WorldJobs().threadCount(), threads));
        c.note(TextFormat("job pool: %u workers", WorldJobs().threadCount()));
        S.originX = site.originX();
        S.originY = site.originY();
        S.R = c.field->radius;
        const s0world::View v = s0world::Active()->view();
        const Vector3 home = Vector3Normalize(c.body->toLocalOf(player.position, c.world.renderOrigin));
        auto beside = [&](float east, float north) {
            return Vector3Normalize(Vector3Add(home, Vector3Add(Vector3Scale(v.anchor.east, east / S.R), Vector3Scale(v.anchor.north, north / S.R))));
        };
        S.pit = beside(8.0f, 0.0f);
        S.open = beside(0.0f, 8.0f);
        TerrainEdit e{ Vector3Scale(S.pit, S.R + c.field->elevation(S.pit)), 3.0f, 0.0f };
        e.carve = true;
        ApplyTerrainEdits(*c.body, &e, 1, EditCause::Test);
        { // DIAG (#6576), throwaway
            const Vector3 l = c.body->toLocalOf(player.position, c.world.renderOrigin);
            const Vector3 cam = c.body->toLocalOf(c.world.renderOrigin + c.world.camera.position, c.world.renderOrigin);
            printf("DIAG dig tick %lld sim %.4f center %.9g %.9g %.9g player %.9g %.9g %.9g camera %.9g %.9g %.9g loadTimeouts %d\n", (long long)tick, c.T,
                   e.center.x, e.center.y, e.center.z, l.x, l.y, l.z, cam.x, cam.y, cam.z, Scenario_LoadTimeouts());
            printf("DIAG anchor up %.9g %.9g %.9g east %.9g %.9g %.9g origin %d %d\n", v.anchor.up.x, v.anchor.up.y, v.anchor.up.z,
                   v.anchor.east.x, v.anchor.east.y, v.anchor.east.z, S.originX, S.originY);
        }
        S.next = kPourTick;
    } else if (S.pours < kPours) {
        const bool inPit = S.pours % 2 == 0;
        const Vector3 d = inPit ? S.pit : S.open;
        const float extra = S.pours == kPours - 1 && EnvFlag("RAYLIBGAME_STATE_HASH_BREAK") ? 1e-6f : 0.0f;
        const float m3 = 0.25f + extra;
        const float got = s0water::Pour(*c.body, Vector3Scale(d, S.R + c.field->elevation(d) + (inPit ? -0.5f : 0.5f)), m3);
        if (got <= 0.0f) return !c.check("the pour was taken", false, TextFormat("pour %d: %.6f m^3", S.pours, got));
        S.next = ++S.pours < kPours ? tick + kPourEvery : kEarlyTick;
    } else {
        // The window never moved: a move swaps in when its build is done, which no tick pins.
        c.check("the window stayed where it was", site.originX() == S.originX && site.originY() == S.originY);
        c.check("no dug column still waits", s0world::Active()->waitingBlocks() == 0);
        HashNow(c, tick == kEarlyTick ? "running" : "later");
        if (tick == kEarlyTick) S.next = kLateTick;
        else return true;
    }
    return false;
}

void Define(ScenarioDef& s, unsigned threads) {
    s.goldenName = "determinism/state-hash-s0";
    s.tags = { "water", "determinism", "local" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" }, { "RAYLIBGAME_JOB_THREADS", std::to_string(threads) } };
    s.timeout = 600.0;
    s.loading = [] { // DIAG (#6576), throwaway: what a long loading screen waits for
        static int n = 0;
        if (n++ % 3000) return;
        const WorldIdleWait w = WorldIdleWaitInfo();
        printf("DIAG loading frame %d idle %d generation %d builds %d jobsBusy %d results %d uploads %d queued %d running %d\n", n, WorldIdle() ? 1 : 0,
               w.generationActive, w.foregroundBuilds, (int)w.foregroundJobsBusy, w.foregroundResults, w.foregroundPendingUploads, (int)WorldJobs().queued(), (int)WorldJobs().running());
    };
    s.step("dig and pour at fixed window ticks; hash S0's water and the edits twice", 500.0, [threads](ScenarioCtx& c) {
        if (c.frame == 0) S = State{};
        const bool done = Run(c, threads);
        if (done) gFixedFrameTime = 0.0f;
        return done;
    });
}

} // namespace

SCENARIO("determinism/state-hash-s0-t1") { Define(s, 1); }
SCENARIO("determinism/state-hash-s0-t4") { Define(s, 4); }
SCENARIO("determinism/state-hash-s0-t16") { Define(s, 16); }
