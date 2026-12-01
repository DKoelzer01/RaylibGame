// magic/spell-bolt-bench (#2767; the spell grammar #2578, phase 2 PR P4): the cost of many bolts at once. Report only: the
// numbers are notes, the checks are that every bolt started and ended. 8 casters x 16 bolts (kSpellCarriersPerCaster) = 128
// shots through SpellCarriers_Launch, in a ring around the player and down into the ground 6 m below their start, so they
// arrive within a few ticks of each other. Reported: the frame time (wall clock) while they fly against the frames before,
// and the most arrivals in one sim tick. The casters are made-up ids: the ends go to a counting sink, not to the cast host.
// Timing on the sandbox or the runner is a rough figure (-O1 or a shared machine); it is here to show a blow-up, not to gate.
#include "scenario.h"
#include "mana.h"
#include "player.h"
#include "projectiles.h"
#include "simclock.h"
#include "spellcarriers.h"
#include "spellhost.h"
#include "spelltokens.h"
#include "world.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <raymath.h>
#include <string>

namespace {
constexpr int kCasters = 8, kBolts = kSpellCarriersPerCaster;
struct St {
    double last = -1.0, idleSum = 0.0, idleMax = 0.0, flySum = 0.0, flyMax = 0.0;
    int idleFrames = 0, flyFrames = 0;
    int launched = 0, arrived = 0, solid = 0, shots0 = 0;
    long long launchTick = 0, lastArrival = 0;
    std::map<long long, int> perTick;
} S;
double FrameMs() {
    const double now = GetTime(); // wall-clock: a frame's cost
    const double ms = S.last < 0.0 ? 0.0 : (now - S.last) * 1000.0;
    S.last = now;
    return ms;
}
}

SCENARIO("magic/spell-bolt-bench") {
    s.tags = { "magic", "factory" }; // "factory": the runner scenario part that carries the magic ones
    s.world = ScenarioWorld::Sandbox;
    s.env = { { "RAYLIBGAME_MAGIC", "1" }, { "RAYLIBGAME_MAGIC_ALL", "1" } };
    s.timeout = 90.0;

    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        SpellHost_EnsureTables();
        SpellHost_Reset();
        return true;
    });
    s.step("frames with no bolt", 10.0, [](ScenarioCtx& c) {
        const double ms = FrameMs();
        if (c.t < 0.5) return false;
        S.idleSum += ms; S.idleMax = std::max(S.idleMax, ms); ++S.idleFrames;
        return S.idleFrames >= 60;
    });
    s.step("128 bolts", 5.0, [](ScenarioCtx& c) {
        const int bolt = SpellTokens_Find("bolt");
        if (!c.check("the bolt token ships", bolt >= 0)) { c.fail("no bolt"); return true; }
        SpellCarriers_Init([](const SpellCarrierEnd& e) {
            ++S.arrived;
            S.solid += e.what == CarrierEnd::Solid;
            ++S.perTick[SimTick()];
            S.lastArrival = SimTick();
        });
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        const Vector3 up = Vector3Normalize(feet);
        const Vector3 f0 = c.body->dirToLocal(player.forward);
        const Vector3 flat = Vector3Normalize(Vector3Subtract(f0, Vector3Scale(up, Vector3DotProduct(f0, up))));
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(flat, up));
        S.shots0 = Projectiles_Count();
        S.launchTick = SimTick();
        const int fire = Mana_Find("fire"), frost = Mana_Find("frost");
        for (int k = 0; k < kCasters; ++k)
            for (int b = 0; b < kBolts; ++b) {
                const int n = k * kBolts + b;
                const float a = 2.0f * PI * (float)n / (float)(kCasters * kBolts);
                const float r = 4.0f + 0.5f * (float)k;   // rings 4 to 7.5 m out
                const Vector3 out = Vector3Add(Vector3Scale(flat, cosf(a) * r), Vector3Scale(side, sinf(a) * r));
                SpellCtx from;
                from.caster = (uint64_t)(k + 1);
                from.body = c.body->netId;
                from.origin = DVec3(Vector3Add(Vector3Add(feet, out), Vector3Scale(up, 6.0f)));
                from.dir = Vector3Scale(up, -1.0f);
                if (SpellCarriers_Launch(from, SpellTokens_All()[bolt], n % 2 ? fire : frost, kFindCreature, false, 0xFFFFFFFFu) != 0) ++S.launched;
            }
        c.eq("bolts launched", S.launched, kCasters * kBolts);
        c.eq("shots in the projectile core", Projectiles_Count() - S.shots0, kCasters * kBolts);
        S.last = -1.0;
        return true;
    });
    s.step("they fly and land", 20.0, [](ScenarioCtx& c) {
        const double ms = FrameMs();
        if (ms > 0.0) { S.flySum += ms; S.flyMax = std::max(S.flyMax, ms); ++S.flyFrames; }
        c.waitingFor("the arrivals (" + std::to_string(S.arrived) + " of " + std::to_string(S.launched) + ")");
        if (S.arrived < S.launched) {
            if (c.t > 17.0) {   // (the rows live 15 s: every shot has ended by now)
                c.fail("only " + std::to_string(S.arrived) + " of " + std::to_string(S.launched) + " bolts ended");
                return true;
            }
            return false;
        }
        int most = 0;
        for (const auto& kv : S.perTick) most = std::max(most, kv.second);
        c.eq("every bolt ended", S.arrived, S.launched);
        c.eq("the shots are gone", Projectiles_Count(), S.shots0);
        c.eq("no carrier is left", SpellCarriers_Live(), 0);
        c.note("ended on the ground: " + std::to_string(S.solid) + " of " + std::to_string(S.arrived) + "; ticks from launch to the last: " + std::to_string(S.lastArrival - S.launchTick));
        c.note("most arrivals in one sim tick: " + std::to_string(most) + " (over " + std::to_string(S.perTick.size()) + " ticks)");
        c.note("frame ms with no bolt: mean " + std::to_string(S.idleFrames ? S.idleSum / S.idleFrames : 0.0) + ", max " + std::to_string(S.idleMax) + " (" + std::to_string(S.idleFrames) + " frames)");
        c.note("frame ms with 128 bolts: mean " + std::to_string(S.flyFrames ? S.flySum / S.flyFrames : 0.0) + ", max " + std::to_string(S.flyMax) + " (" + std::to_string(S.flyFrames) + " frames)");
        SpellHost_Reset();   // (the next real launch sets the cast host's sink again)
        return true;
    });
}
