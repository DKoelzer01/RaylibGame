#include "watercaves.h"

#include "audio.h"
#include "fluid.h"
#include "player.h"
#include "profiler.h"
#include "rivers.h"
#include "s0sound.h"
#include "scene.h"
#include "soundscape.h"
#include "voxel.h"
#include "weather.h"
#include "world.h"
#include "worldtypes.h"

#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <random>

float WaterCaves_RiverLoudness(float halfWidth, float depth, float slope, float flowShare) {
    // The discharge's size (width x depth) and how fast it runs (its slope): a 2 m brook murmurs, a 20 m river on a steep
    // reach roars. Square roots keep big rivers from drowning the rest.
    const float size = std::clamp(sqrtf(std::max(0.0f, halfWidth * 2.0f * depth)) / 8.0f, 0.0f, 1.0f);
    const float rush = std::clamp(0.4f + sqrtf(std::max(0.0f, slope)) * 6.0f, 0.4f, 1.0f);
    return std::clamp(flowShare, 0.0f, 1.0f) * std::clamp(0.25f + 0.75f * size, 0.0f, 1.0f) * rush;
}

float WaterCaves_FlowLoudness(float discharge) {
    if (discharge < 0.02f) return 0.0f;                         // still water is silent
    return std::clamp(sqrtf(discharge) * 0.6f, 0.0f, 1.0f);    // ~2.8 m^3/s: full
}

float WaterCaves_S0RiverLoudness(float halfWidth, float depth, float slope, float flowM3s) {
    return WaterCaves_RiverLoudness(halfWidth, depth, slope, WaterCaves_FlowLoudness(flowM3s));
}

float WaterCaves_S0SideLoudness(bool byRiver, float halfWidth, float depth, float slope, float flowM3s) {
    return byRiver ? WaterCaves_S0RiverLoudness(halfWidth, depth, slope, flowM3s) : WaterCaves_FlowLoudness(flowM3s);
}

float WaterCaves_DripInterval(float depth, float random01) {
    const float wetness = std::clamp((depth - 3.0f) / 30.0f, 0.0f, 1.0f);   // deeper caves are wetter, up to 33 m
    const float mean = 4.0f - 2.8f * wetness;                              // 4 s near a mouth .. 1.2 s deep down
    return mean * (0.4f + 1.2f * std::clamp(random01, 0.0f, 1.0f));
}

float WaterCaves_StreamLoudness(float radius, float wetness, float dist) {
    const float size = std::clamp(radius / 5.0f, 0.0f, 1.0f);                              // a 5 m passage full, a 2 m crawl quiet
    const float near = std::clamp(1.0f - std::max(0.0f, dist - 12.0f) / 48.0f, 0.0f, 1.0f); // full within 12 m, gone at 60 m
    return std::clamp(wetness, 0.0f, 1.0f) * (0.3f + 0.7f * size) * near;
}

namespace {
    constexpr int kFlowSlots = 7;      // the listener's 8 m cell and its six neighbours
    int riverEm[3] = { -1, -1, -1 };   // along the river's course: upstream, nearest, downstream
    int flowEm[kFlowSlots] = { -1, -1, -1, -1, -1, -1, -1 };
    int mouthEm = -1, rumbleEm = -1;
    int streamEm[2] = { -1, -1 };
    float riverAim[3] = {}, riverVol[3] = {}, flowAim[kFlowSlots] = {}, flowVol[kFlowSlots] = {}; // the scan's loudness, and on its way there
    double nextScan = 0.0, nextCave = 0.0, nextDrip = 0.0;
    std::mt19937 rng(99);
    std::uniform_real_distribution<float> u01(0.0f, 1.0f);

    int Sound(const char* name) { const int s = Audio_Sound(name); return s; }

    int Emitter(int& slot, const char* sound, AudioBus bus, const AudioAttenuation& att, bool positional = true) {
        if (slot >= 0) return slot;
        const int snd = Sound(sound);
        if (snd >= 0) slot = Audio_EmitterCreate(snd, bus, AudioPriority::Low, att, positional);
        return slot;
    }

    WaterCavesSounding sounding; // of the last scan

    void Rivers(Planetoid& p, const PlanetField& pf, const DVec3& local) {
        const RiverNetwork* net = pf.rivers();
        float loud = 0.0f;
        Vector3 centre{}, down{};
        float halfWidth = 0.0f, depth = 0.0f, slope = 0.0f;
        const float r = (float)local.length();
        const Vector3 lf = local.toFloat();
        const Vector3 dir = Vector3Scale(lf, 1.0f / r);
        if (net) {
            const RiverNetwork::Hit h = net->nearest(dir, 150.0f);
            if (h.found && h.piece >= 0 && h.depth > 0.05f) {
                if (!Fluid::Simulated(p, Vector3Scale(dir, pf.radius + h.level - 0.3f)))
                    loud = WaterCaves_RiverLoudness(h.halfWidth, h.depth, h.slope, net->flowOf(h.piece));
                depth = h.depth;
                slope = h.slope;
                // The centreline point: across the river from here, on whichever side its distance shrinks.
                down = Vector3Normalize(Vector3Subtract(h.down, Vector3Scale(dir, Vector3DotProduct(h.down, dir))));
                const Vector3 across = Vector3CrossProduct(dir, down);
                const RiverNetwork::Hit a = net->nearest(Vector3Normalize(Vector3Add(lf, Vector3Scale(across, 3.0f))), 150.0f);
                const float side = a.found && a.dist < h.dist ? 1.0f : -1.0f;
                centre = Vector3Add(Vector3Scale(dir, pf.radius + h.level), Vector3Scale(across, side * h.dist));
                halfWidth = h.halfWidth;
            }
        }
        AudioAttenuation att;
        att.refDistance = std::max(3.0f, halfWidth);
        att.maxDistance = 150.0f;
        att.lowpassDistance = 90.0f;
        sounding.river = 0;
        for (int k = 0; k < 3; ++k) {
            Vector3 at = Vector3Add(centre, Vector3Scale(down, 30.0f * (k - 1)));
            if (depth > 0.0f && k != 1) { // the river's own level there: below a fall or a steep reach it is far from the listener's
                const Vector3 atDir = Vector3Normalize(at);
                const RiverNetwork::Hit e = net->nearest(atDir, 150.0f);
                if (e.found && e.piece >= 0) at = Vector3Scale(atDir, pf.radius + e.level);
            }
            // (#6031) each emitter by its own point: where S0 holds it, S0's flow there, so a dammed river is not heard
            float v = loud;
            if (depth > 0.0f && s0sound::Holds(p, pf, at))
                v = WaterCaves_S0RiverLoudness(halfWidth, depth, slope,
                                               s0sound::Around(p, pf, at, std::max(5.0f, halfWidth + 3.0f)).flowM3s);
            v *= k == 1 ? 1.0f : 0.7f;
            riverAim[k] = v;
            sounding.river += v > 0.01f;
            if (riverEm[k] < 0 && v <= 0.0f) continue;
            if (Emitter(riverEm[k], "water", AudioBus::Ambience, att) < 0) continue;
            if (depth > 0.0f) {
                Audio_EmitterSetPosition(riverEm[k], p.toWorldD(DVec3(at)));
                Audio_EmitterSetPitch(riverEm[k], 1.0f - 0.3f * std::clamp(halfWidth / 20.0f, 0.0f, 1.0f) + 0.04f * (k - 1)); // big rivers deeper
            }
        }
    }

    void SimulatedFlow(Planetoid& p, const PlanetField& pf, const DVec3& local) {
        // Only where the simulation holds water nearby (a cheap look first).
        const Vector3 lf = local.toFloat();
        const bool any = Fluid::AnyWaterNear(p, lf, 16.0f, 0.2f); // (WaterAt at 16 m read 2 M cells a site, #1736)
        AudioAttenuation att;
        att.refDistance = 2.0f;
        att.maxDistance = 40.0f;
        att.lowpassDistance = 30.0f;
        const float cell = 8.0f;
        const Vector3 c0 = { (floorf(lf.x / cell) + 0.5f) * cell, (floorf(lf.y / cell) + 0.5f) * cell, (floorf(lf.z / cell) + 0.5f) * cell };
        static const Vector3 kOff[kFlowSlots] = { { 0, 0, 0 }, { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
        sounding.flow = 0;
        for (int k = 0; k < kFlowSlots; ++k) {
            float loud = 0.0f;
            const Vector3 at = Vector3Add(c0, Vector3Scale(kOff[k], cell));
            if (any) loud = WaterCaves_FlowLoudness(Vector3Length(Fluid::FlowAt(p, at, 5.0f))); // (keeps the spot watched)
            if (s0sound::Holds(p, pf, at, true)) { // (#6031) S0's flow, not the hidden old water's; cave water under its bed stays
                // A river's course is Rivers()'s: not heard a second time here.
                const RiverNetwork::Hit h = pf.rivers() ? pf.rivers()->nearest(Vector3Normalize(at), 60.0f) : RiverNetwork::Hit{};
                const bool river = h.found && h.piece >= 0 && h.depth > 0.05f && h.dist < h.halfWidth + 5.0f;
                // Water beside a river is rated on that river's scale: a 0.06 m^3/s spill by a brook was louder than the
                // brook itself and switched on as the listener's cells reached it (#6210).
                const bool byRiver = h.found && h.piece >= 0 && h.depth > 0.05f;
                loud = river ? 0.0f
                             : WaterCaves_S0SideLoudness(byRiver, h.halfWidth, h.depth, h.slope, s0sound::Around(p, pf, at, 5.0f).flowM3s);
            }
            flowAim[k] = loud;
            sounding.flow += loud > 0.01f;
            if (flowEm[k] < 0 && loud <= 0.0f) continue;
            if (Emitter(flowEm[k], "water", AudioBus::Ambience, att) < 0) continue;
            Audio_EmitterSetPosition(flowEm[k], p.toWorldD(DVec3(at)));
            Audio_EmitterSetPitch(flowEm[k], 1.1f + 0.03f * k);
        }
    }

    // Once a frame: no jump when S0's window comes, moves or goes.
    void Ease(const int* em, const float* aim, float* vol, int n, float dt) {
        for (int k = 0; k < n; ++k) {
            vol[k] = s0sound::Smooth(vol[k], aim[k] > 0.01f ? aim[k] : 0.0f, dt);
            if (em[k] < 0) continue;
            Audio_EmitterSetVolume(em[k], vol[k]);
            Audio_EmitterSetPlaying(em[k], vol[k] >= s0sound::kSilent);
        }
    }

    void Caves(Scene& world, Planetoid& p, const PlanetField& pf, const DVec3& local, float depth, float air) {
        const Vector3 lf = local.toFloat();
        const float r = Vector3Length(lf);
        const Vector3 dir = Vector3Scale(lf, 1.0f / r);
        const double now = GetTime();
        if (now >= nextCave) {
            nextCave = now + 1.0;
            // Wind at the nearest cave mouth within 80 m: a hollow, higher wind, stronger with the weather's.
            Vector3 at{}, out{};
            const bool mouth = air > 0.1f && pf.nearestCaveMouth(dir, 80.0f, at, out);
            AudioAttenuation att;
            att.refDistance = 4.0f;
            att.maxDistance = 70.0f;
            att.lowpassDistance = 50.0f;
            if (Emitter(mouthEm, "wind", AudioBus::Ambience, att) >= 0) {
                const float wind = Vector3Length(Weather_Here().wind);
                const float v = mouth ? air * (0.25f + 0.5f * std::clamp(wind / 10.0f, 0.0f, 1.0f)) : 0.0f;
                if (mouth) Audio_EmitterSetPosition(mouthEm, p.toWorldD(DVec3(at)));
                Audio_EmitterSetVolume(mouthEm, v);
                Audio_EmitterSetPitch(mouthEm, 1.35f);
                Audio_EmitterSetPlaying(mouthEm, v > 0.01f);
            }
            // Under a volcano, below ground: the deep rumble (lava tubes, #1063).
            const float under = std::clamp((depth - 3.0f) / 12.0f, 0.0f, 1.0f);
            const float volcano = under > 0.0f ? pf.volcanoWeight(Vector3Scale(dir, pf.radius)) : 0.0f;
            if (Emitter(rumbleEm, "bed_rumble", AudioBus::Ambience, {}, false) >= 0) {
                Audio_EmitterSetVolume(rumbleEm, 0.8f * under * volcano);
                Audio_EmitterSetPlaying(rumbleEm, under * volcano > 0.01f);
            }
            // (#1357) A stream in the wet passages near the listener underground: the two nearest within
            // 60 m (karst river caves #1052, wet lowlands #1226), louder for bigger passages.
            std::vector<PlanetField::WetPassage> wet;
            if (depth > 3.0f && air > 0.1f) pf.wetPassagesNear(lf, 60.0f, 2, wet);
            AudioAttenuation satt;
            satt.refDistance = 4.0f;
            satt.maxDistance = 80.0f;
            satt.lowpassDistance = 50.0f;
            for (int k = 0; k < 2; ++k) {
                if (Emitter(streamEm[k], "water", AudioBus::Ambience, satt) < 0) break;
                const float loud = k < (int)wet.size() ? WaterCaves_StreamLoudness(wet[k].radius, wet[k].wetness, wet[k].dist) : 0.0f;
                if (loud > 0.0f) Audio_EmitterSetPosition(streamEm[k], p.toWorldD(DVec3(wet[k].at)));
                Audio_EmitterSetVolume(streamEm[k], loud);
                Audio_EmitterSetPitch(streamEm[k], 1.0f + 0.03f * k);
                Audio_EmitterSetPlaying(streamEm[k], loud > 0.01f);
            }
        }
        // Drips from the ceiling, underground and in air.
        if (depth > 3.0f && air > 0.1f && now >= nextDrip) {
            nextDrip = now + WaterCaves_DripInterval(depth, u01(rng));
            static int drip = -2;
            if (drip == -2) drip = Sound("drip");
            if (drip < 0) return;
            // A spot 1.5-7 m around the listener, the ceiling straight above it (render space).
            const Vector3 upW = p.dirToWorld(dir);
            const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(upW, fabsf(upW.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
            const Vector3 t2 = Vector3CrossProduct(upW, t1);
            const float a = 6.2831853f * u01(rng), rr = 1.5f + 5.5f * u01(rng);
            const Vector3 from = Vector3Add(world.camera.position, Vector3Add(Vector3Scale(t1, cosf(a) * rr), Vector3Scale(t2, sinf(a) * rr)));
            TerrainHit hit;
            if (!RaycastTerrain(world, Ray{ from, upW }, 12.0f, hit)) return;
            AudioAttenuation att;
            att.refDistance = 1.5f;
            att.maxDistance = 30.0f;
            att.lowpassDistance = 25.0f;
            Audio_PlaySoundAt(drip, world.renderOrigin + hit.point, AudioBus::Ambience, AudioPriority::Low, 0.35f + 0.3f * u01(rng),
                              0.8f + 0.5f * u01(rng), att);
        }
    }
}

WaterCavesSounding WaterCaves_Scan(Planetoid& p, const PlanetField& pf, const DVec3& local) {
    Rivers(p, pf, local);
    SimulatedFlow(p, pf, local);
    return sounding;
}

void WaterCaves_Reset() {
    for (int& e : riverEm) { Audio_EmitterDestroy(e); e = -1; }
    for (int& e : flowEm) { Audio_EmitterDestroy(e); e = -1; }
    for (float& v : riverVol) v = 0.0f;
    for (float& v : riverAim) v = 0.0f;
    for (float& v : flowVol) v = 0.0f;
    for (float& v : flowAim) v = 0.0f;
    Audio_EmitterDestroy(mouthEm); mouthEm = -1;
    Audio_EmitterDestroy(rumbleEm); rumbleEm = -1;
    for (int& e : streamEm) { Audio_EmitterDestroy(e); e = -1; }
}

void WaterCaves_Update(Scene& world, float dt) {
    if (!Audio_V2()) return;
    Planetoid* p = player.nearest;
    const PlanetField* pf = p ? dynamic_cast<const PlanetField*>(p->field.get()) : nullptr;
    if (!pf) return;
    PROFILE_SCOPE("audio:water and caves");
    const DVec3 local = p->toLocalD(Audio_GetListener().pos);
    if (local.length() < 1.0) return;
    const double now = GetTime();
    if (now >= nextScan) { // rivers and simulated flow twice a second
        nextScan = now + 0.5;
        { PROFILE_SCOPE("audio:rivers"); Rivers(*p, *pf, local); }
        { PROFILE_SCOPE("audio:flow"); SimulatedFlow(*p, *pf, local); }
    }
    Ease(riverEm, riverAim, riverVol, 3, dt);
    Ease(flowEm, flowAim, flowVol, kFlowSlots, dt);
    { PROFILE_SCOPE("audio:caves"); Caves(world, *p, *pf, local, -Soundscape_HeightAboveGround(), Soundscape_Air()); }
}

void Audio_DebugDump(const char* tag); // tmp harness only (#6210)

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1242): river and flow loudness, drip timing ----
#include "unit_helpers.h"

TEST(WaterCaves, RiversByTheirFlowAndADivertedRiverIsQuiet) {
    const float brook = WaterCaves_RiverLoudness(1.0f, 0.4f, 0.002f, 1.0f);
    const float river = WaterCaves_RiverLoudness(10.0f, 3.0f, 0.002f, 1.0f);
    const float rapids = WaterCaves_RiverLoudness(10.0f, 3.0f, 0.03f, 1.0f);
    EXPECT_GT(brook, 0.0f);
    EXPECT_GT(river, brook);
    EXPECT_GT(rapids, river);
    EXPECT_LE(rapids, 1.0f);
    EXPECT_FLOAT_EQ(WaterCaves_RiverLoudness(10.0f, 3.0f, 0.03f, 0.0f), 0.0f);           // dammed dry
    EXPECT_NEAR(WaterCaves_RiverLoudness(10.0f, 3.0f, 0.03f, 0.25f), 0.25f * rapids, 1e-6f); // a quarter of its water
}

TEST(WaterCaves, FlowLoudnessAndDrips) {
    EXPECT_FLOAT_EQ(WaterCaves_FlowLoudness(0.0f), 0.0f);
    EXPECT_FLOAT_EQ(WaterCaves_FlowLoudness(0.01f), 0.0f);
    EXPECT_GT(WaterCaves_FlowLoudness(0.5f), WaterCaves_FlowLoudness(0.1f));
    EXPECT_FLOAT_EQ(WaterCaves_FlowLoudness(100.0f), 1.0f);
    EXPECT_LT(WaterCaves_DripInterval(40.0f, 0.5f), WaterCaves_DripInterval(4.0f, 0.5f)); // deeper drips more
    for (float r : { 0.0f, 0.5f, 1.0f }) {
        EXPECT_GT(WaterCaves_DripInterval(10.0f, r), 0.3f);
        EXPECT_LT(WaterCaves_DripInterval(10.0f, r), 7.0f);
    }
}

TEST(WaterCaves, S0RiversFollowS0sFlow) {
    const float slow = WaterCaves_S0RiverLoudness(6.0f, 1.0f, 0.01f, 0.2f);
    EXPECT_FLOAT_EQ(WaterCaves_S0RiverLoudness(6.0f, 1.0f, 0.01f, 0.0f), 0.0f);  // dry
    EXPECT_FLOAT_EQ(WaterCaves_S0RiverLoudness(6.0f, 1.0f, 0.01f, 0.01f), 0.0f); // still
    EXPECT_GT(slow, 0.0f);
    EXPECT_GT(WaterCaves_S0RiverLoudness(6.0f, 1.0f, 0.01f, 1.0f), slow);
    EXPECT_FLOAT_EQ(WaterCaves_S0RiverLoudness(6.0f, 1.0f, 0.01f, 3.3f), WaterCaves_RiverLoudness(6.0f, 1.0f, 0.01f, 1.0f)); // as today
}

TEST(WaterCaves, S0WaterBesideARiverIsNoLouderThanTheRiver) {
    const float brook = WaterCaves_S0RiverLoudness(1.0f, 0.5f, 0.0007f, 0.675f);
    EXPECT_LT(WaterCaves_S0SideLoudness(true, 1.0f, 0.5f, 0.0007f, 0.064f), 0.5f * brook); // the spill on its bank
    EXPECT_FLOAT_EQ(WaterCaves_S0SideLoudness(false, 1.0f, 0.5f, 0.0007f, 0.064f), WaterCaves_FlowLoudness(0.064f)); // a dug channel
}

TEST(WaterCaves, StreamLoudnessFadesWithDistanceAndGrowsWithPassage) {
    EXPECT_FLOAT_EQ(WaterCaves_StreamLoudness(5.0f, 1.0f, 0.0f), 1.0f);
    EXPECT_NEAR(WaterCaves_StreamLoudness(2.0f, 1.0f, 12.0f), 0.58f, 0.001f); // 0.3 + 0.7 * 2/5
    EXPECT_FLOAT_EQ(WaterCaves_StreamLoudness(5.0f, 1.0f, 60.0f), 0.0f);
    EXPECT_FLOAT_EQ(WaterCaves_StreamLoudness(5.0f, 0.0f, 5.0f), 0.0f);
    EXPECT_GT(WaterCaves_StreamLoudness(5.0f, 1.0f, 10.0f), WaterCaves_StreamLoudness(2.0f, 1.0f, 10.0f));
    EXPECT_GT(WaterCaves_StreamLoudness(5.0f, 0.5f, 20.0f), WaterCaves_StreamLoudness(5.0f, 0.25f, 20.0f));
    EXPECT_LE(WaterCaves_StreamLoudness(20.0f, 1.0f, 0.0f), 1.0f);
}

// ---- Temporary render (not for any PR, #6210): the river and flow emitters through the game's audio path to raw floats ----
#include <chrono>
#include <cstdio>
#include <mutex>
#include <string>
#include <thread>
namespace {
    std::mutex gWavLock;
    std::vector<float> gWav;
    bool gWavOn = false;
    void Capture(void* data, unsigned int frames) {
        std::lock_guard<std::mutex> g(gWavLock);
        if (gWavOn) gWav.insert(gWav.end(), (float*)data, (float*)data + 2 * frames);
    }
    struct Spot { Vector3 dir, across; float level, halfWidth, depth, slope; float flow[3]{}, aim = 0; int held = 0; };
}

TEST(S0RiverRender, Wav) {
    const char* out = getenv("S0SOUND_WAV");
    if (!out) GTEST_SKIP();
    constexpr float R = 60000.0f;
    Planetoid p("terra", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, R);
    auto field = std::make_shared<PlanetField>(42u, R, false);
    field->bakeErosion("/cache/out/render6210.erosion");
    p.field = field;
    const PlanetField& pf = *field;
    const RiverNetwork* net = pf.rivers();
    ASSERT_TRUE(net);
    printf("baked; bake-native %d\n", (int)net->bakeNative()); fflush(stdout);

    std::vector<Spot> slow, fast;
    // the two places picked from the survey run (20261225-025800 log)
    for (Vector3 pick : { Vector3{ -0.69890f, -0.24110f, -0.67335f }, Vector3{ -0.66970f, -0.33930f, -0.66059f } }) {
        const Vector3 dir = Vector3Normalize(pick);
        const RiverNetwork::Hit h = net->nearest(dir, 100.0f);
        ASSERT_TRUE(h.found && h.piece >= 0);
        std::vector<Spot>* list = slow.empty() ? &slow : &fast;
        Vector3 down = Vector3Normalize(Vector3Subtract(h.down, Vector3Scale(dir, Vector3DotProduct(h.down, dir))));
        Vector3 across = Vector3Normalize(Vector3CrossProduct(dir, down));
        // walk in on the side with the lower ground
        auto ground = [&](float m) { return pf.elevation(Vector3Normalize(Vector3Add(Vector3Scale(dir, R), Vector3Scale(across, m)))); };
        if (ground(30.0f) + ground(60.0f) > ground(-30.0f) + ground(-60.0f)) across = Vector3Negate(across);
        list->push_back({ dir, across, h.level, h.halfWidth, h.depth, h.slope });
    }
    printf("candidates: slow %zu fast %zu\n", slow.size(), fast.size()); fflush(stdout);

    auto listener = [&](const Spot& s, float m, Vector3& d) {
        d = Vector3Normalize(Vector3Add(Vector3Scale(s.dir, R), Vector3Scale(s.across, m)));
        return Vector3Scale(d, R + std::max(pf.elevation(d), s.level) + 1.7f);
    };
    auto s0On = [&](const Spot& s) {
        s0world::Reset();
        s0world::SetMaker(s0world::PlanetMaker());
        s0world::SetWorldSetting(true);
        s0world::SetDrawn(true);
        const Vector3 at = Vector3Scale(s.dir, R + std::max(pf.elevation(s.dir), s.level) + 1.7f);
        const auto t0 = std::chrono::steady_clock::now();
        int after = 0;
        while (after < 200 && std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() < 240.0) {
            s0world::Frame(&p, at, 0.1);
            s0world::Wait();
            const s0world::World* w = s0world::Active();
            if (w && w->view().now) ++after;
            else std::this_thread::sleep_for(std::chrono::milliseconds(20));
        }
        return after >= 200;
    };
    auto s0Off = [&] { s0world::Reset(); s0world::SetWorldSetting(false); s0world::SetDrawn(false); };

    ASSERT_TRUE(Audio_Sound("water") < 0); // not up yet
    Audio_Init();
    ASSERT_TRUE(Audio_V2());

    for (std::vector<Spot>* list : { &slow })
        for (Spot& s : *list) {
            const bool ok = s0On(s);
            if (ok) {
                for (int k = 0; k < 3; ++k) {
                    Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(s.dir, R), Vector3Scale(Vector3CrossProduct(s.across, s.dir), 30.0f * (k - 1))));
                    const RiverNetwork::Hit e = net->nearest(d, 150.0f);
                    const Vector3 at = Vector3Scale(d, R + e.level);
                    const bool holds = s0sound::Holds(p, pf, at);
                    s.held += holds;
                    s.flow[k] = holds ? s0sound::Around(p, pf, at, std::max(5.0f, s.halfWidth + 3.0f)).flowM3s : -1.0f;
                }
                Vector3 d;
                const Vector3 at = listener(s, 5.0f, d);
                Rivers(p, pf, DVec3(at));
                s.aim = riverAim[1];
                WaterCaves_Reset();
            }
            printf("cand %s ok %d lat/dir %.5f %.5f %.5f halfW %.2f depth %.2f slope %.4f naturalLoud %.3f S0 flow up/mid/down %.3f %.3f %.3f held %d S0aim %.3f\n",
                   list == &slow ? "slow" : "fast", ok, s.dir.x, s.dir.y, s.dir.z, s.halfWidth, s.depth, s.slope,
                   WaterCaves_RiverLoudness(s.halfWidth, s.depth, s.slope, 1.0f), s.flow[0], s.flow[1], s.flow[2], s.held, s.aim);
            fflush(stdout);
        }
    const Spot* pick[2] = { nullptr, nullptr };
    for (const Spot& s : slow) if (s.held == 3 && s.aim > 0.05f && (!pick[0] || s.aim < pick[0]->aim)) pick[0] = &s;
    for (const Spot& s : fast) if (s.held == 3 && s.aim > 0.05f && (!pick[1] || s.aim > pick[1]->aim)) pick[1] = &s;
    ASSERT_TRUE(pick[0]);

    AttachAudioMixedProcessor(Capture);
    using clock = std::chrono::steady_clock;
    for (int which = 0; which < 1; ++which)
        for (int s0 = 1; s0 >= 0; --s0) {
            const Spot& s = *pick[which];
            if (s0) ASSERT_TRUE(s0On(s)); else s0Off();
            WaterCaves_Reset();
            auto last = clock::now();
            const auto t0 = last;
            double nextScanAt = 0.0, recFrom = -1, t = 0;
            const std::string name = std::string(which ? "fast" : "slow") + "-" + (s0 ? "s0" : "today");
            int step = -1, sec = -1;
            size_t logged = 0;
            for (;;) {
                std::this_thread::sleep_for(std::chrono::milliseconds(16));
                const auto now = clock::now();
                const float dt = std::chrono::duration<float>(now - last).count();
                last = now;
                t = std::chrono::duration<double>(now - t0).count();
                const double walked = recFrom < 0 ? 0.0 : std::min(20.0, t - recFrom);
                const float m = 60.0f - 55.0f * (float)(walked / 20.0);
                Vector3 d;
                const Vector3 at = listener(s, m, d);
                Audio_SetListener(DVec3(at), Vector3Negate(s.across), d);
                if (t >= nextScanAt) { nextScanAt = t + 0.5; Rivers(p, pf, DVec3(at)); SimulatedFlow(p, pf, DVec3(at)); }
                Ease(riverEm, riverAim, riverVol, 3, dt);
                Ease(flowEm, flowAim, flowVol, kFlowSlots, dt);
                Audio_Update();
                if (recFrom < 0 && t > 4.0) { std::lock_guard<std::mutex> g(gWavLock); gWav.clear(); gWavOn = true; recFrom = t; }
                if (recFrom >= 0 && (int)((t - recFrom) / 5.0) > step) {
                    step = (int)((t - recFrom) / 5.0);
                    float flowMax = 0.0f;
                    for (float v : flowVol) flowMax = std::max(flowMax, v);
                    printf("%s t %d m %.1f eyeOverRiver %.1f river %.3f %.3f %.3f flowMax %.3f\n", name.c_str(), step * 5, m,
                           Vector3Length(at) - R - s.level, riverVol[0], riverVol[1], riverVol[2], flowMax);
                }
                if (recFrom >= 0 && (int)(t - recFrom) > sec && which == 0) { // one line set a second, the slow brook
                    sec = (int)(t - recFrom);
                    char tag[48];
                    snprintf(tag, sizeof tag, "L %s %d", name.c_str(), sec);
                    double sum = 0; size_t n = 0;
                    {
                        std::lock_guard<std::mutex> g(gWavLock);
                        for (size_t i = logged; i < gWav.size(); ++i, ++n) sum += (double)gWav[i] * gWav[i];
                        logged = gWav.size();
                    }
                    const RiverNetwork::Hit h = net->nearest(d, 150.0f);
                    printf("%s m %.1f found %d riverDist %.2f piece %d halfW %.2f depth %.2f eye %.2f rmsPast1s %.1f holdsListener %d anyWater %d\n", tag, m,
                           (int)h.found, h.dist, h.piece, h.halfWidth, h.depth, Vector3Length(at) - R - s.level,
                           10.0 * log10(sum / std::max<size_t>(1, n) + 1e-30), (int)s0sound::Holds(p, pf, at),
                           (int)Fluid::AnyWaterNear(p, at, 16.0f, 0.2f));
                    for (int k = 0; k < 3; ++k) {
                        if (riverEm[k] < 0) { printf("%s river %d none aim %.3f\n", tag, k, riverAim[k]); continue; }
                        printf("%s river %d em %d aim %.4f vol %.4f\n", tag, k, riverEm[k], riverAim[k], riverVol[k]);
                    }
                    const float cell = 8.0f;
                    const Vector3 c0 = { (floorf(at.x / cell) + 0.5f) * cell, (floorf(at.y / cell) + 0.5f) * cell, (floorf(at.z / cell) + 0.5f) * cell };
                    static const Vector3 kO[7] = { { 0, 0, 0 }, { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
                    for (int k = 0; k < 7; ++k) {
                        const Vector3 c = Vector3Add(c0, Vector3Scale(kO[k], cell));
                        const bool holds = s0sound::Holds(p, pf, c, true);
                        const s0world::Water w = holds ? s0sound::Around(p, pf, c, 5.0f) : s0world::Water{};
                        printf("%s flow %d em %d holds %d flowM3s %.3f m3 %.2f oldFlow %.3f aim %.4f vol %.4f dist %.1f\n", tag, k, flowEm[k], (int)holds,
                               w.flowM3s, w.m3, Vector3Length(Fluid::FlowAt(p, c, 5.0f)), flowAim[k], flowVol[k], Vector3Distance(c, at));
                    }
                    Audio_DebugDump(tag);
                    fflush(stdout);
                }
                if (recFrom >= 0 && t - recFrom >= 20.0) break;
            }
            std::lock_guard<std::mutex> g(gWavLock);
            gWavOn = false;
            printf("%s frames %zu in %.3f s %s\n", name.c_str(), gWav.size() / 2, t - recFrom, Audio_SpatialBackend());
            FILE* f = fopen((std::string(out) + "/" + name + ".f32").c_str(), "wb");
            ASSERT_TRUE(f);
            fwrite(gWav.data(), sizeof(float), gWav.size(), f);
            fclose(f);
        }
    DetachAudioMixedProcessor(Capture);
    WaterCaves_Reset();
    s0Off();
    Audio_Shutdown();
}
#endif
