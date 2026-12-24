#include "s0sound.h"

#include "audio.h"
#include "s0surface.h"
#include "s0terrain.h"
#include "s0world.h"
#include "scene.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"

#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <map>

namespace s0sound {

float Loudness(float flowM3s, float dropM) {
    if (!(flowM3s > 0.0f) || !(dropM > 0.0f)) return 0.0f;
    return std::min(1.0f, sqrtf(flowM3s * dropM / kFullPower));
}

float Smooth(float now, float target, float dt) {
    const float next = now + (target - now) * (1.0f - expf(-std::max(0.0f, dt) / kFadeS));
    return target <= 0.0f && next < kSilent ? 0.0f : next;
}

std::vector<Fall> Group(const s0snap::Snapshot& s, const std::vector<uint8_t>* loaded) {
    struct Cell { float power = 0, x = 0, y = 0, z = 0, lip = -1e9f, land = 1e9f; bool seen = false; };
    std::map<std::pair<int, int>, Cell> cells;
    for (const s0snap::Drop& d : s.drop) {
        const float lip = d.lipBedM + d.lipDepthM, h = lip - d.landM, power = d.q * s.cellM * h;
        if (!(d.q > 0 && d.lipDepthM > 0 && h > 0)) continue;
        if (loaded && !(*loaded)[(size_t)d.j * s.nx + d.i]) continue;
        Cell& c = cells[{ (int)(d.i * s.cellM / kCellM), (int)(d.j * s.cellM / kCellM) }];
        c.power += power;
        c.x += power * (d.li + 0.5f) * s.cellM;
        c.y += power * (d.lj + 0.5f) * s.cellM;
        c.z += power * d.landM;
        c.lip = std::max(c.lip, lip);
        c.land = std::min(c.land, d.landM);
    }
    std::vector<Fall> out;
    for (auto& [key, first] : cells) {
        if (first.seen) continue;
        first.seen = true;
        Cell sum = first;
        std::vector<std::pair<int, int>> todo{ key };
        while (!todo.empty()) {
            const auto at = todo.back();
            todo.pop_back();
            for (int dx = -1; dx <= 1; ++dx)
                for (int dy = -1; dy <= 1; ++dy) {
                    const auto it = cells.find({ at.first + dx, at.second + dy });
                    if (it == cells.end() || it->second.seen) continue;
                    Cell& c = it->second;
                    c.seen = true;
                    sum.power += c.power; sum.x += c.x; sum.y += c.y; sum.z += c.z;
                    sum.lip = std::max(sum.lip, c.lip);
                    sum.land = std::min(sum.land, c.land);
                    todo.push_back(it->first);
                }
        }
        const float drop = sum.lip - sum.land;
        out.push_back({ sum.x / sum.power, sum.y / sum.power, sum.z / sum.power, sum.power / drop, drop });
    }
    return out;
}

namespace {
    bool SpotOn() {
        static const bool on = getenv("RAYLIBGAME_FALLS_DRAW") && getenv("RAYLIBGAME_FALLS_DRAW")[0] == '1';
        return on;
    }

    struct Roar { int em = -1; Vector3 at{}; float volume = 0, target = 0; }; // at: body-local
    Roar roars[kRoars];
}

bool Holds(const Planetoid& body, const PlanetField& pf, Vector3 local) {
    // The point on a frame's tangent plane, m from (originX, originY), and m over its floor; false: not over the floor.
    auto on = [&](Vector3 up, Vector3 east, Vector3 north, float radius, float floorRadius, float originX, float originY, Vector3& out) {
        const float along = Vector3DotProduct(local, up);
        if (along <= 0) return false;
        out = { Vector3DotProduct(local, east) / along * radius - originX, Vector3DotProduct(local, north) / along * radius - originY,
                Vector3Length(local) - floorRadius };
        return out.z >= 0;
    };
    Vector3 q{};
    const s0surface::Source src = s0surface::SpotSource();
    if (SpotOn() && src.snap && pf.terrainSeed() == s0terrain::kFieldSeed) {
        const s0snap::Snapshot& snap = *src.snap;
        if (on(src.up, src.east, src.north, src.radius, src.floorRadius, (float)src.originX, (float)src.originY, q) && q.x >= 0 &&
            q.x < (float)snap.nx * snap.cellM && q.y >= 0 && q.y < (float)snap.ny * snap.cellM && q.z < (float)snap.nz * snap.cellM)
            return true;
    }
    s0world::Cover c; // region columns: the region is centred on up
    if (!(s0world::CoverNow(body, c) &&
          on(c.anchor.up, c.anchor.east, c.anchor.north, c.anchor.radius, c.floorRadius, -0.5f * (float)c.regionNx,
             -0.5f * (float)c.regionNy, q) &&
          q.x >= (float)c.x0 && q.x < (float)c.x1 && q.y >= (float)c.y0 && q.y < (float)c.y1 && q.z < (float)c.layers))
        return false;
    // A column the window has not loaded keeps the old water (as s0surface::Source::loaded), and so its sounds.
    const s0world::World* w = s0world::Active();
    if (!w) return false;
    const s0world::View v = w->view();
    if (!v.now || !v.loaded) return true;
    const int i = (int)std::floor(q.x) - v.originX, j = (int)std::floor(q.y) - v.originY;
    return i >= 0 && j >= 0 && i < v.now->nx && j < v.now->ny && (*v.loaded)[(size_t)j * v.now->nx + i] != 0;
}

void Drive(Planetoid* p, std::vector<std::pair<float, std::pair<Vector3, float>>> near, float dt);

void Update(Scene& world, float dt) {
    Planetoid* p = world.objects.empty() ? nullptr : dynamic_cast<Planetoid*>(world.objects[0].get());
    const PlanetField* pf = p ? dynamic_cast<const PlanetField*>(p->field.get()) : nullptr;
    std::vector<std::pair<float, std::pair<Vector3, float>>> near; // distance, (foot, loudness)
    if (pf) {
        s0surface::Source src;
        if (SpotOn() && pf->terrainSeed() == s0terrain::kFieldSeed) src = s0surface::SpotSource();
        if (s0world::Cover c; !src.snap && s0world::CoverNow(*p, c)) src = s0surface::WindowSource();
        if (src.snap) {
            const Vector3 cam = p->toLocal(world.camera.position);
            for (const Fall& f : Group(*src.snap, src.loaded)) {
                const Vector3 at = s0surface::Local(src, f.x, f.y, f.z).toFloat();
                const float d = Vector3Distance(at, cam), loud = Loudness(f.flow, f.drop);
                if (d < 220.0f && loud >= kSilent) near.push_back({ d, { at, loud } });
            }
        }
    }
    Drive(p, near, dt);
}

void Drive(Planetoid* p, std::vector<std::pair<float, std::pair<Vector3, float>>> near, float dt) {
    std::sort(near.begin(), near.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    if (near.size() > kRoars) near.resize(kRoars);
    // A fall keeps its emitter (the nearest within 8 m), so it fades and never jumps; a new one takes a silent emitter.
    for (Roar& r : roars) r.target = 0.0f;
    for (const auto& [d, fall] : near) {
        Roar* best = nullptr;
        for (Roar& r : roars)
            if (r.volume > 0 && r.target <= 0 && Vector3Distance(r.at, fall.first) < 8.0f &&
                (!best || Vector3Distance(r.at, fall.first) < Vector3Distance(best->at, fall.first)))
                best = &r;
        for (Roar& r : roars)
            if (!best && r.volume <= 0 && r.target <= 0) best = &r;
        if (!best) continue; // all still fading: in a moment
        best->at = fall.first;
        best->target = fall.second;
    }
    static int snd = -2;
    for (Roar& r : roars) {
        r.volume = Smooth(r.volume, r.target, dt);
        if (r.volume <= 0) {
            if (r.em >= 0) Audio_EmitterSetPlaying(r.em, false);
            continue;
        }
        if (!Audio_V2()) continue;
        if (snd == -2) snd = Audio_Sound("bed_waterfall");
        if (r.em < 0 && snd >= 0) {
            AudioAttenuation att;
            att.refDistance = 6.0f;
            att.maxDistance = 220.0f;
            att.lowpassDistance = 120.0f;
            r.em = Audio_EmitterCreate(snd, AudioBus::Ambience, AudioPriority::Low, att, true);
        }
        if (r.em < 0) continue;
        Audio_EmitterSetPosition(r.em, p ? p->toWorldD(DVec3(r.at)) : DVec3(r.at)); // null: the render test
        Audio_EmitterSetVolume(r.em, r.volume);
        Audio_EmitterSetPitch(r.em, 1.05f - 0.3f * r.volume);
        Audio_EmitterSetPlaying(r.em, r.volume >= kSilent);
    }
}

void Reset() {
    for (Roar& r : roars) {
        Audio_EmitterDestroy(r.em);
        r = Roar{};
    }
}

int Roaring() {
    return (int)std::count_if(std::begin(roars), std::end(roars), [](const Roar& r) { return r.volume >= kSilent; });
}

} // namespace s0sound

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(S0Sound, LoudnessGrowsWithFlowAndDropAndIsZeroWhenDry) {
    EXPECT_EQ(s0sound::Loudness(0.0f, 10.0f), 0.0f);
    EXPECT_EQ(s0sound::Loudness(3.0f, 0.0f), 0.0f);
    EXPECT_GT(s0sound::Loudness(0.1f, 6.0f), 0.0f);
    EXPECT_GT(s0sound::Loudness(1.0f, 6.0f), s0sound::Loudness(0.1f, 6.0f));
    EXPECT_GT(s0sound::Loudness(1.0f, 12.0f), s0sound::Loudness(1.0f, 6.0f));
    EXPECT_EQ(s0sound::Loudness(100.0f, 100.0f), 1.0f);
}

TEST(S0Sound, TheVolumeIsSmoothedAndEndsAtZero) {
    float v = s0sound::Smooth(0.0f, 1.0f, 1.0f / 60.0f);
    EXPECT_GT(v, 0.0f);
    EXPECT_LT(v, 0.1f); // no click
    for (int k = 0; k < 300; ++k) v = s0sound::Smooth(v, 1.0f, 1.0f / 60.0f);
    EXPECT_NEAR(v, 1.0f, 0.01f);
    EXPECT_GT(s0sound::Smooth(v, 0.0f, 1.0f / 60.0f), 0.9f);
    for (int k = 0; k < 300; ++k) v = s0sound::Smooth(v, 0.0f, 1.0f / 60.0f);
    EXPECT_EQ(v, 0.0f);
}

TEST(S0Sound, NeighbouringDropsAreOneFall) {
    s0snap::Snapshot s = s0snap::BuildMockSnapshot(); // one fall, 13 faces
    const auto one = s0sound::Group(s);
    ASSERT_EQ(one.size(), 1u);
    float power = 0;
    for (const s0snap::Drop& d : s.drop) power += d.q * s.cellM * (d.lipBedM + d.lipDepthM - d.landM);
    EXPECT_NEAR(one[0].flow * one[0].drop, power, 1e-3f);
    s0snap::Drop far = s.drop[0];
    far.i = 10; far.j = 10;
    s.drop.push_back(far);
    EXPECT_EQ(s0sound::Group(s).size(), 2u);
    const std::vector<uint8_t> none((size_t)s.nx * s.ny, 0);
    EXPECT_TRUE(s0sound::Group(s, &none).empty());
    for (s0snap::Drop& d : s.drop) d.q = 0;
    EXPECT_TRUE(s0sound::Group(s).empty());
}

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
}

// Temporary (not for the PR): the game's own audio path, mixed by raylib on a device with no hardware, to raw floats.
TEST(S0SoundRender, Wav) {
    const char* dir = getenv("S0SOUND_WAV");
    if (!dir) GTEST_SKIP();
    Audio_Init();
    ASSERT_TRUE(Audio_V2());
    AttachAudioMixedProcessor(Capture);
    using clock = std::chrono::steady_clock;
    struct Case { const char* name; float flow, dist; };
    for (const Case& c : { Case{ "trickle_10m", 0.1f, 10.0f }, Case{ "full_10m", 6.0f, 10.0f },
                           Case{ "trickle_30m", 0.1f, 30.0f }, Case{ "full_30m", 6.0f, 30.0f } }) {
        s0snap::Snapshot s = s0snap::BuildMockSnapshot();
        for (s0snap::Drop& d : s.drop) {
            d.lipBedM = 10.0f; d.lipDepthM = 0.3f; d.landM = 3.3f;
            d.q = c.flow / ((float)s.drop.size() * s.cellM);
        }
        const auto falls = s0sound::Group(s);
        ASSERT_EQ(falls.size(), 1u);
        const float loud = s0sound::Loudness(falls[0].flow, falls[0].drop);
        s0sound::Reset();
        auto last = clock::now();
        const auto t0 = last;
        double recFrom = -1, t = 0;
        for (;;) {
            std::this_thread::sleep_for(std::chrono::milliseconds(16));
            const auto now = clock::now();
            const float dt = std::chrono::duration<float>(now - last).count();
            last = now;
            t = std::chrono::duration<double>(now - t0).count();
            Audio_SetListener(DVec3{ 0, 0, 0 }, { 0, 0, -1 }, { 0, 1, 0 });
            s0sound::Drive(nullptr, { { c.dist, { Vector3{ 0, 0, -c.dist }, loud } } }, dt);
            Audio_Update();
            if (recFrom < 0 && t > 4.0) { std::lock_guard<std::mutex> g(gWavLock); gWav.clear(); gWavOn = true; recFrom = t; }
            if (recFrom >= 0 && t - recFrom >= 15.0) break;
        }
        std::lock_guard<std::mutex> g(gWavLock);
        gWavOn = false;
        int count = 0, voiced = 0;
        Audio_EmitterStats(count, voiced);
        printf("%s flow %.3f drop %.3f loud %.4f pitch %.4f frames %zu in %.3f s emitters %d voiced %d voiceGain %.5f %s\n", c.name,
               falls[0].flow, falls[0].drop, loud, 1.05f - 0.3f * loud, gWav.size() / 2, t - recFrom, count, voiced,
               Audio_DebugVoiceGain(0), Audio_SpatialBackend());
        FILE* f = fopen((std::string(dir) + "/" + c.name + ".f32").c_str(), "wb");
        ASSERT_TRUE(f);
        fwrite(gWav.data(), sizeof(float), gWav.size(), f);
        fclose(f);
    }
    DetachAudioMixedProcessor(Capture);
    s0sound::Reset();
    Audio_Shutdown();
}
#endif
