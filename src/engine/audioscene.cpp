#include "audioscene.h"
#include "terrainmaterial.h"

#include "plots.h"       // kCellSize
#include "scene.h"
#include "world.h"
#include "worldtypes.h"

#include <algorithm>
#include <cmath>

AudioMat AudioMatOfVoxel(VoxelMaterial m) {
    // (#2785) terrain_materials.txt `audio`, by name, resolved once per material (an unknown name: rock)
    static const std::vector<AudioMat> of = [] {
        static const char* const kNames[] = { "generic", "rock", "soil", "gravel", "snow", "wood", "metal", "glass", "brick" };
        static_assert(sizeof(kNames) / sizeof(kNames[0]) == (size_t)AudioMat::Count, "an AudioMat without a name");
        std::vector<AudioMat> v((size_t)VoxelMaterial::Count, AudioMat::Rock);
        for (size_t i = 0; i < v.size(); ++i)
            for (int k = 0; k < (int)AudioMat::Count; ++k)
                if (TerrainMaterial_Get((int)i).audio == kNames[k]) v[i] = (AudioMat)k;
        return v;
    }();
    return (size_t)m < of.size() ? of[(size_t)m] : AudioMat::Rock;
}

namespace {
    Vector3 Local(const AudioScene::Body& b, Vector3 p) {
        const double x = p.x, y = p.y, z = p.z;
        return { (float)(b.b.x + b.A[0][0] * x + b.A[0][1] * y + b.A[0][2] * z),
                 (float)(b.b.y + b.A[1][0] * x + b.A[1][1] * y + b.A[1][2] * z),
                 (float)(b.b.z + b.A[2][0] * x + b.A[2][1] * y + b.A[2][2] * z) };
    }
    Vector3 LocalDir(const AudioScene::Body& b, Vector3 d) {
        return { (float)(b.A[0][0] * d.x + b.A[0][1] * d.y + b.A[0][2] * d.z),
                 (float)(b.A[1][0] * d.x + b.A[1][1] * d.y + b.A[1][2] * d.z),
                 (float)(b.A[2][0] * d.x + b.A[2][1] * d.y + b.A[2][2] * d.z) };
    }
    Vector3 At(Vector3 o, Vector3 d, float t) { return { o.x + d.x * t, o.y + d.y * t, o.z + d.z * t }; }
    float Len(Vector3 v) { return sqrtf(v.x * v.x + v.y * v.y + v.z * v.z); }
    float Dot(Vector3 a, Vector3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
}

float AudioTerrainStep(float t, float gapM, bool longRay) {
    return std::clamp(gapM * 0.5f, 0.25f, longRay && t > 20.0f ? 20.0f : 8.0f);
}

float AudioScene::terrainHit(const Body& b, Vector3 o, Vector3 dir, float lo, float hi, AudioMat* mat, bool longRay) const {
    const DensityField& f = *b.field;
    const TerrainDeltas* e = b.edits.get();
    auto dens = [&](float t) { return f.density(Local(b, At(o, dir, t)), e); };
    auto hitAt = [&](float t) {
        if (mat) {
            const Vector3 L = Local(b, At(o, dir, t));
            const int m = e ? e->materialAt(L) : -1;
            *mat = AudioMatOfVoxel(m >= 0 ? (VoxelMaterial)m : f.material(L, f.baseDensity(L)));
        }
        return t;
    };
    float t = lo, prev = lo;
    float d = dens(t);
    if (d >= ISO_LEVEL) return hitAt(t);
    while (t < hi) {
        // The density says roughly how far the surface is (DENSITY_GRADIENT per local unit across it): step half that,
        // 0.25-8 m, so open air is crossed in a few samples and a wall thicker than a quarter metre is never stepped over.
        const float gapM = (ISO_LEVEL - d) / DENSITY_GRADIENT / b.localPerMetre;
        prev = t;
        t = std::min(hi, t + AudioTerrainStep(t, gapM, longRay));
        d = dens(t);
        if (d >= ISO_LEVEL) {
            float a = prev, c = t;
            for (int i = 0; i < 6; ++i) { const float m = 0.5f * (a + c); if (dens(m) >= ISO_LEVEL) c = m; else a = m; }
            return hitAt(c);
        }
        if (t >= hi) break;
    }
    return -1.0f;
}

float AudioScene::plotHit(const Body& b, const GrassBlockPlot& p, Vector3 o, Vector3 dir, float lo, float hi, AudioMat* mat) const {
    // Into plot space (metres along east, up, north from the plot's origin, body-local units).
    const Vector3 L0 = Local(b, At(o, dir, lo));
    const DVec3 rel = DVec3(L0) - p.origin;
    const Vector3 r = { (float)rel.x, (float)rel.y, (float)rel.z };
    const Vector3 P0 = { Dot(r, p.east), Dot(r, p.up), Dot(r, p.north) };
    const Vector3 Ld = LocalDir(b, dir);
    const Vector3 D = { Dot(Ld, p.east), Dot(Ld, p.up), Dot(Ld, p.north) }; // per audio metre
    const float len = hi - lo;
    // Skip plots the segment passes far from (their cells lie within `radius` of the plot origin).
    {
        const float dd = Dot(D, D);
        const float s = dd > 0.0f ? std::clamp(-Dot(P0, D) / dd, 0.0f, len) : 0.0f;
        const Vector3 c = At(P0, D, s);
        if (Len(c) > p.radius + 2.0f * kCellSize) return -1.0f;
    }
    // Amanatides-Woo through the 0.5 m cells.
    int cell[3] = { (int)floorf(P0.x / kCellSize), (int)floorf(P0.y / kCellSize), (int)floorf(P0.z / kCellSize) };
    const float pos[3] = { P0.x, P0.y, P0.z }, dv[3] = { D.x, D.y, D.z };
    int step[3];
    float tMax[3], tDelta[3];
    for (int k = 0; k < 3; ++k) {
        if (dv[k] > 1e-9f) { step[k] = 1; tMax[k] = ((cell[k] + 1) * kCellSize - pos[k]) / dv[k]; tDelta[k] = kCellSize / dv[k]; }
        else if (dv[k] < -1e-9f) { step[k] = -1; tMax[k] = (cell[k] * kCellSize - pos[k]) / dv[k]; tDelta[k] = -kCellSize / dv[k]; }
        else { step[k] = 0; tMax[k] = 1e30f; tDelta[k] = 1e30f; }
    }
    float t = 0.0f;
    for (int it = 0; it < 4096 && t <= len; ++it) {
        const Int3 c{ cell[0], cell[1], cell[2] };
        if (p.cells.count(c)) {
            if (mat) *mat = p.solid.count(c) ? AudioMat::Brick : AudioMat::Glass; // panes, small parts: thin
            return lo + t;
        }
        const int k = tMax[0] < tMax[1] ? (tMax[0] < tMax[2] ? 0 : 2) : (tMax[1] < tMax[2] ? 1 : 2);
        t = tMax[k];
        tMax[k] += tDelta[k];
        cell[k] += step[k];
    }
    return -1.0f;
}

float AudioScene::closestHit(Vector3 o, Vector3 dir, float tMin, float tMax, AudioMat* mat, const Vector3* listenerAt, bool longRay) const {
    const Vector3 lis = listenerAt ? *listenerAt : listener;
    // The ends of the ray at a sound (not at the listener) get a margin.
    auto margin = [&](Vector3 end) { const Vector3 d = { end.x - lis.x, end.y - lis.y, end.z - lis.z }; return Len(d) < 0.5f ? 0.05f : kSourceMargin; };
    const float lo = tMin + margin(At(o, dir, tMin));
    const float hi = tMax - margin(At(o, dir, tMax));
    if (hi <= lo) return -1.0f;
    float best = -1.0f;
    AudioMat bestMat = AudioMat::Generic, m = AudioMat::Generic;
    for (const Body& b : bodies) {
        if (!b.field) continue;
        const float top = best >= 0.0f ? best : hi;
        const float t = terrainHit(b, o, dir, lo, top, mat ? &m : nullptr, longRay);
        if (t >= 0.0f && (best < 0.0f || t < best)) { best = t; bestMat = m; }
        if (b.plots)
            for (const GrassBlockPlot& p : *b.plots) {
                const float t2 = plotHit(b, p, o, dir, lo, best >= 0.0f ? best : hi, mat ? &m : nullptr);
                if (t2 >= 0.0f && (best < 0.0f || t2 < best)) { best = t2; bestMat = m; }
            }
    }
    if (mat && best >= 0.0f) *mat = bestMat;
    return best;
}

bool AudioScene::underCover(Vector3 at) const {
    for (const Body& b : bodies) {
        if (!b.field) continue;
        const Vector3 L = Local(b, at);
        const Vector3 up = b.field->fallbackUp(L);
        for (const float h : { 1.0f, 2.0f, 4.0f, 8.0f }) {
            const float u = h * b.localPerMetre;
            if (b.field->density({ L.x + up.x * u, L.y + up.y * u, L.z + up.z * u }, b.edits.get()) >= ISO_LEVEL) return true;
        }
        if (!b.plots) continue;
        for (const GrassBlockPlot& p : *b.plots) {
            const DVec3 rel = DVec3(L) - p.origin;
            const Vector3 r = { (float)rel.x, (float)rel.y, (float)rel.z };
            const Vector3 P = { Dot(r, p.east), Dot(r, p.up), Dot(r, p.north) };
            if (Len(P) > p.radius + 8.0f) continue;
            for (float h = 1.0f; h <= 8.0f; h += kCellSize)
                if (p.cells.count(Int3{ (int)floorf(P.x / kCellSize), (int)floorf((P.y + h) / kCellSize), (int)floorf(P.z / kCellSize) }))
                    return true;
        }
    }
    return false;
}

const AudioMatProps& AudioMatPropsOf(AudioMat m) {
    // Steam Audio's reference materials (absorption L/M/H, scattering, transmission L/M/H); soil and snow are guesses.
    static const AudioMatProps kProps[(int)AudioMat::Count] = {
        { { 0.10f, 0.20f, 0.30f }, 0.05f, { 0.100f, 0.050f, 0.030f } }, // generic
        { { 0.13f, 0.20f, 0.24f }, 0.05f, { 0.015f, 0.002f, 0.001f } }, // rock
        { { 0.30f, 0.40f, 0.50f }, 0.10f, { 0.020f, 0.005f, 0.002f } }, // soil (between rock and gravel)
        { { 0.60f, 0.70f, 0.80f }, 0.05f, { 0.031f, 0.012f, 0.008f } }, // gravel
        { { 0.45f, 0.75f, 0.90f }, 0.10f, { 0.050f, 0.020f, 0.010f } }, // snow (soft: absorbs the highs)
        { { 0.11f, 0.07f, 0.06f }, 0.05f, { 0.070f, 0.014f, 0.005f } }, // wood
        { { 0.20f, 0.07f, 0.06f }, 0.05f, { 0.200f, 0.025f, 0.010f } }, // metal
        { { 0.06f, 0.03f, 0.02f }, 0.05f, { 0.060f, 0.044f, 0.011f } }, // glass
        { { 0.03f, 0.04f, 0.07f }, 0.05f, { 0.015f, 0.015f, 0.015f } }, // brick
    };
    return kProps[(int)m < (int)AudioMat::Count ? (int)m : 0];
}

AudioEnclosure AudioScene::enclosure(Vector3 at, int rays, float maxDistance) const {
    AudioEnclosure e;
    int hits = 0;
    float sum = 0.0f, abs[3] = { 0, 0, 0 };
    std::vector<Vector3> pts; // the hit points, from `at`
    const float golden = 2.39996323f; // a Fibonacci sphere: evenly spread directions
    for (int i = 0; i < rays; ++i) {
        const float y = 1.0f - 2.0f * (i + 0.5f) / rays, r = sqrtf(std::max(0.0f, 1.0f - y * y)), phi = golden * i;
        const Vector3 d = { r * cosf(phi), y, r * sinf(phi) };
        AudioMat m = AudioMat::Generic;
        const float t = closestHit(at, d, 0.0f, maxDistance, &m, &at);
        if (t < 0.0f) continue;
        ++hits;
        sum += t;
        pts.push_back(At({ 0, 0, 0 }, d, t));
        const AudioMatProps& p = AudioMatPropsOf(m);
        for (int b = 0; b < 3; ++b) abs[b] += p.absorption[b];
    }
    e.hitFraction = rays > 0 ? (float)hits / rays : 0.0f;
    e.meanDistance = hits ? sum / hits : maxDistance;
    for (int b = 0; b < 3; ++b) e.absorption[b] = hits ? abs[b] / hits : 1.0f;
    // Shape: the two hit points farthest apart give the length and axis, the point farthest off that axis the half width.
    // Unlike spreads about `at`, this hardly depends on where in the room the listener stands.
    auto sub = [](Vector3 a, Vector3 b) { return Vector3{ a.x - b.x, a.y - b.y, a.z - b.z }; };
    Vector3 end{}, axis{};
    float length = 0.0f;
    for (size_t i = 0; i < pts.size(); ++i)
        for (size_t j = i + 1; j < pts.size(); ++j) {
            const float l = Len(sub(pts[j], pts[i]));
            if (l > length) { length = l; end = pts[i]; axis = sub(pts[j], pts[i]); }
        }
    if (length > 0.0f) {
        float halfWidth = 0.0f;
        for (const Vector3& p : pts) {
            const Vector3 v = sub(p, end);
            const float along = Dot(v, axis) / length;
            halfWidth = std::max(halfWidth, sqrtf(std::max(0.0f, Dot(v, v) - along * along)));
        }
        e.elongation = length / std::max(0.1f, 2.0f * halfWidth);
    }
    return e;
}

const AudioReverbParams& AudioReverbParamsOf(AudioReverbPreset p) {
    static const AudioReverbParams kPresets[(int)AudioReverbPreset::Count] = {
        { { 0.3f, 0.25f, 0.2f }, 0.04f }, // open: a short, faint tail off the ground
        { { 2.8f, 2.2f, 1.6f }, 0.60f },  // cave (or a closed room)
        { { 2.0f, 1.7f, 1.2f }, 0.45f },  // tunnel
    };
    return kPresets[(int)p < (int)AudioReverbPreset::Count ? (int)p : 0];
}

AudioReverbPreset AudioReverbPresetFromEnclosure(const AudioEnclosure& e) {
    if (e.hitFraction < 0.75f) return AudioReverbPreset::Open; // open ground: about half the rays see the sky
    return e.elongation >= 1.7f ? AudioReverbPreset::Tunnel : AudioReverbPreset::Cave;
}

void AudioReverbFromEnclosure(const AudioEnclosure& e, float rt60[3], float& wet) {
    const float l = std::max(1.0f, e.meanDistance); // mean free path ~ 4 V / S
    for (int b = 0; b < 3; ++b) {
        // Rays that escape never come back: count them as absorbed.
        const float aEff = std::clamp(1.0f - e.hitFraction * (1.0f - e.absorption[b]), 0.01f, 0.999f);
        rt60[b] = std::clamp(0.161f * l / (4.0f * -logf(1.0f - aEff)), 0.1f, 6.0f); // Eyring
    }
    const float closed = std::clamp((e.hitFraction - 0.4f) / 0.6f, 0.0f, 1.0f);
    wet = 0.6f * closed * sqrtf(closed); // open ground (~half the rays hit) stays nearly dry
}

std::shared_ptr<const AudioScene> AudioScene_Snapshot(Scene& world, const DVec3& listenerGlobal, float range) {
    auto s = std::make_shared<AudioScene>();
    s->origin = listenerGlobal;
    for (auto& obj : world.objects) {
        Planetoid* p = dynamic_cast<Planetoid*>(obj.get());
        if (!p || !p->field || p->vehicle) continue;
        const double reach = (double)p->field->maxRadius() * p->scale + range;
        if (!p->flat && (listenerGlobal - p->worldPos).length() > reach) continue;
        AudioScene::Body b;
        b.field = p->field;
        b.edits = p->edits;
        b.plots = Grass_BlockersOf(p->field.get());
        b.b = p->toLocalD(listenerGlobal);
        const DVec3 axes[3] = { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };
        for (int k = 0; k < 3; ++k) {
            const DVec3 c = p->toLocalD(listenerGlobal + axes[k]) - b.b; // column k: one global metre along axis k
            b.A[0][k] = c.x; b.A[1][k] = c.y; b.A[2][k] = c.z;
        }
        b.localPerMetre = p->scale > 0.0f ? 1.0f / p->scale : 1.0f;
        s->bodies.push_back(std::move(b));
    }
    return s;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1293): rays against a ground plane, a wall of part cells, the margins at a sound's end ----
#include "unit_helpers.h"
#include <cstdlib>

namespace {
// Solid below y = 0 (body-local), density changing DENSITY_GRADIENT per unit across it.
class PlaneField : public DensityField {
public:
    float baseDensity(Vector3 p) const override { return ISO_LEVEL - p.y * DENSITY_GRADIENT; }
    VoxelMaterial material(Vector3, float) const override { return VoxelMaterial::Grass; }
    Vector3 fallbackUp(Vector3) const override { return { 0, 1, 0 }; }
    float maxRadius() const override { return 1e6f; }
};

class SlabField : public DensityField {
public:
    float baseDensity(Vector3 p) const override {
        const float d = p.x < 30.0f ? 30.0f - p.x : (p.x > 34.0f ? p.x - 34.0f : 0.0f); // solid slab x in [30,34]
        return ISO_LEVEL - d * DENSITY_GRADIENT;
    }
    VoxelMaterial material(Vector3, float) const override { return VoxelMaterial::Grass; }
    Vector3 fallbackUp(Vector3) const override { return { 0, 1, 0 }; }
    float maxRadius() const override { return 1e6f; }
};

AudioScene PlaneScene(float listenerHeight) {
    AudioScene s;
    AudioScene::Body b;
    b.field = std::make_shared<PlaneField>();
    b.b = { 0, listenerHeight, 0 }; // the audio origin (the listener) stands this high over the ground
    s.bodies.push_back(b);
    return s;
}
} // namespace

TEST(AudioScene, GroundBlocksRaysThroughItOnly) {
    const AudioScene s = PlaneScene(1.7f);
    AudioMat m = AudioMat::Generic;
    // Straight down from the listener: ground 1.7 m below.
    const float t = s.closestHit({ 0, 0, 0 }, { 0, -1, 0 }, 0.0f, 10.0f, &m);
    EXPECT_NEAR(t, 1.7f, 0.05f);
    EXPECT_EQ(m, AudioMat::Soil);
    // Level, over the ground: nothing.
    EXPECT_FALSE(s.anyHit({ 0, 0, 0 }, { 1, 0, 0 }, 0.0f, 50.0f));
    // To a source 6 m down under the ground (a cave below): blocked.
    EXPECT_TRUE(s.anyHit({ 0, 0, 0 }, { 0, -1, 0 }, 0.0f, 7.7f));
}

TEST(AudioScene, TerrainStepUnchangedToTwentyMetresThenLarger) {
    EXPECT_FLOAT_EQ(AudioTerrainStep(0.0f, 100.0f, false), 8.0f);
    EXPECT_FLOAT_EQ(AudioTerrainStep(20.0f, 100.0f, true), 8.0f);
    EXPECT_FLOAT_EQ(AudioTerrainStep(20.5f, 100.0f, true), 20.0f);
    EXPECT_FLOAT_EQ(AudioTerrainStep(30.0f, 10.0f, true), 5.0f);
    EXPECT_FLOAT_EQ(AudioTerrainStep(30.0f, 0.1f, true), 0.25f);
    EXPECT_FLOAT_EQ(AudioTerrainStep(30.0f, 100.0f, false), 8.0f);
}

TEST(AudioScene, LongRayStillFindsThickWallBeyondTwentyMetres) {
    AudioScene s;
    AudioScene::Body b;
    b.field = std::make_shared<SlabField>();
    s.bodies.push_back(b);
    EXPECT_NEAR(s.closestHit({ 0, 0, 0 }, { 1, 0, 0 }, 0.0f, 60.0f, nullptr, nullptr, true), 30.0f, 0.05f);
    EXPECT_TRUE(s.anyHit({ 0, 0, 0 }, { 1, 0, 0 }, 0.0f, 60.0f, nullptr, true));
    EXPECT_NEAR(s.closestHit({ 0, 0, 0 }, { 1, 0, 0 }, 0.0f, 60.0f), 30.0f, 0.05f);
}

TEST(AudioScene, SourceHalfInTheGroundIsNotOccludedByItself) {
    const AudioScene s = PlaneScene(1.7f);
    // A sound 10 m away, 0.1 m into the ground (the ray's last ~0.5 m is underground): its last 0.75 m is ignored.
    const Vector3 src = { 10.0f, -1.8f, 0.0f };
    const float d = Len(src);
    const Vector3 dir = { src.x / d, src.y / d, src.z / d };
    EXPECT_FALSE(s.anyHit({ 0, 0, 0 }, dir, 0.0f, d));
    // Traced from the sound's end instead (Steam Audio may go either way): the same.
    const Vector3 back = { -dir.x, -dir.y, -dir.z };
    EXPECT_FALSE(s.anyHit(src, back, 0.0f, d));
}

TEST(AudioScene, PartCellsBlockAndKnowGlass) {
    AudioScene s;
    AudioScene::Body b;
    b.field = std::make_shared<PlaneField>();
    b.b = { 0, 50, 0 }; // well over the ground
    auto plots = std::make_shared<GrassBlockers>();
    GrassBlockPlot p;
    p.origin = { 0, 50, 0 };
    p.east = { 1, 0, 0 }; p.up = { 0, 1, 0 }; p.north = { 0, 0, 1 };
    for (int y = -4; y < 4; ++y)
        for (int z = -4; z < 4; ++z) {
            p.cells.insert({ 10, y, z });                         // a wall at x = 5..5.5 m
            p.solid.insert({ 10, y, z });
            p.cells.insert({ -10, y, z });                        // a glass pane at x = -5..-4.5 m (not solid)
        }
    p.radius = 8.0f;
    plots->push_back(p);
    b.plots = plots;
    s.bodies.push_back(b);
    AudioMat m = AudioMat::Generic;
    EXPECT_NEAR(s.closestHit({ 0, 0, 0 }, { 1, 0, 0 }, 0.0f, 20.0f, &m), 5.0f, 1e-3f);
    EXPECT_EQ(m, AudioMat::Brick);
    EXPECT_NEAR(s.closestHit({ 0, 0, 0 }, { -1, 0, 0 }, 0.0f, 20.0f, &m), 4.5f, 1e-3f);
    EXPECT_EQ(m, AudioMat::Glass);
    EXPECT_FALSE(s.anyHit({ 0, 0, 0 }, { 0, 0, 1 }, 0.0f, 20.0f));    // along the walls
    EXPECT_FALSE(s.anyHit({ 0, 0, 0 }, { 1, 0, 0 }, 0.0f, 5.6f));     // a sound against the wall: its margin
}

TEST(AudioScene, EnclosureAndReverbOpenGroundVersusAClosedRoom) {
    // Open ground: about half the rays hit (the lower half), little reverb.
    const AudioScene open = PlaneScene(1.7f);
    const AudioEnclosure eo = open.enclosure({ 0, 0, 0 });
    EXPECT_NEAR(eo.hitFraction, 0.5f, 0.05f);
    float rtOpen[3], wetOpen = 0.0f;
    AudioReverbFromEnclosure(eo, rtOpen, wetOpen);
    EXPECT_LT(wetOpen, 0.1f);
    // A closed 7 x 7 x 7 m room of part cells around the listener (brick walls, high over the ground).
    AudioScene room;
    AudioScene::Body b;
    b.field = std::make_shared<PlaneField>();
    b.b = { 0, 100, 0 };
    auto plots = std::make_shared<GrassBlockers>();
    GrassBlockPlot p;
    p.origin = { 0, 100, 0 };
    p.east = { 1, 0, 0 }; p.up = { 0, 1, 0 }; p.north = { 0, 0, 1 };
    for (int x = -7; x <= 7; ++x)
        for (int y = -7; y <= 7; ++y)
            for (int z = -7; z <= 7; ++z)
                if (abs(x) == 7 || abs(y) == 7 || abs(z) == 7) { p.cells.insert({ x, y, z }); p.solid.insert({ x, y, z }); }
    p.radius = 7.0f;
    plots->push_back(p);
    b.plots = plots;
    room.bodies.push_back(b);
    const AudioEnclosure er = room.enclosure({ 0.25f, 0.25f, 0.25f }, 64);
    EXPECT_FLOAT_EQ(er.hitFraction, 1.0f);
    EXPECT_GT(er.meanDistance, 3.0f);
    EXPECT_LT(er.meanDistance, 6.0f);
    EXPECT_NEAR(er.absorption[1], AudioMatPropsOf(AudioMat::Brick).absorption[1], 1e-5f); // (a mean of 64 equal values)
    float rtRoom[3], wetRoom = 0.0f;
    AudioReverbFromEnclosure(er, rtRoom, wetRoom);
    EXPECT_FLOAT_EQ(wetRoom, 0.6f);
    for (int k = 0; k < 3; ++k) { EXPECT_GT(rtRoom[k], rtOpen[k]); EXPECT_GT(rtRoom[k], 1.0f); EXPECT_LE(rtRoom[k], 6.0f); }
    // Nothing anywhere (space): dry, shortest decay.
    AudioEnclosure none;
    float rtNone[3], wetNone = 1.0f;
    AudioReverbFromEnclosure(none, rtNone, wetNone);
    EXPECT_FLOAT_EQ(wetNone, 0.0f);
    EXPECT_FLOAT_EQ(rtNone[0], 0.1f);
    // (#1020) The presets: open ground, the closed room, nothing anywhere.
    EXPECT_EQ(AudioReverbPresetFromEnclosure(eo), AudioReverbPreset::Open);
    EXPECT_EQ(AudioReverbPresetFromEnclosure(er), AudioReverbPreset::Cave);
    EXPECT_EQ(AudioReverbPresetFromEnclosure(none), AudioReverbPreset::Open);
    EXPECT_LT(AudioReverbParamsOf(AudioReverbPreset::Open).wet, AudioReverbParamsOf(AudioReverbPreset::Tunnel).wet);
    EXPECT_LT(AudioReverbParamsOf(AudioReverbPreset::Tunnel).wet, AudioReverbParamsOf(AudioReverbPreset::Cave).wet);
}

TEST(AudioScene, ReverbPresetOfALongNarrowBoreIsTunnel) {
    // A closed 3 x 3 m bore of part cells, 20 m long, along each horizontal axis, high over the ground.
    for (const bool alongX : { true, false }) {
        AudioScene s;
        AudioScene::Body b;
        b.field = std::make_shared<PlaneField>();
        b.b = { 0, 100, 0 };
        auto plots = std::make_shared<GrassBlockers>();
        GrassBlockPlot p;
        p.origin = { 0, 100, 0 };
        p.east = { 1, 0, 0 }; p.up = { 0, 1, 0 }; p.north = { 0, 0, 1 };
        for (int l = -20; l <= 20; ++l)
            for (int y = -3; y <= 3; ++y)
                for (int w = -3; w <= 3; ++w)
                    if (abs(l) == 20 || abs(y) == 3 || abs(w) == 3) {
                        const Int3 c = alongX ? Int3{ l, y, w } : Int3{ w, y, l };
                        p.cells.insert(c); p.solid.insert(c);
                    }
        p.radius = 11.0f;
        plots->push_back(p);
        b.plots = plots;
        s.bodies.push_back(b);
        const AudioEnclosure e = s.enclosure({ 0.25f, 0.25f, 0.25f });
        EXPECT_FLOAT_EQ(e.hitFraction, 1.0f);
        EXPECT_EQ(AudioReverbPresetFromEnclosure(e), AudioReverbPreset::Tunnel) << e.elongation;
    }
}

TEST(AudioScene, UnderCoverBelowGroundAndBelowARoof) {
    AudioScene s = PlaneScene(1.7f);
    EXPECT_FALSE(s.underCover({ 0, 0, 0 }));
    EXPECT_TRUE(s.underCover({ 0, -6.0f, 0 })); // 4.3 m under the ground
    s.bodies[0].b = { 0, 50, 0 };
    auto plots = std::make_shared<GrassBlockers>();
    GrassBlockPlot p;
    p.origin = { 0, 50, 0 };
    p.east = { 1, 0, 0 }; p.up = { 0, 1, 0 }; p.north = { 0, 0, 1 };
    p.cells.insert({ 0, 6, 0 }); // a roof cell 3 m up
    p.radius = 4.0f;
    plots->push_back(p);
    s.bodies[0].plots = plots;
    EXPECT_TRUE(s.underCover({ 0.1f, 0.1f, 0.1f }));
    EXPECT_FALSE(s.underCover({ 3.0f, 0.1f, 0.1f }));
}

TEST(AudioScene, MaterialsByClass) {
    EXPECT_EQ(AudioMatOfVoxel(VoxelMaterial::Granite), AudioMat::Rock);
    EXPECT_EQ(AudioMatOfVoxel(VoxelMaterial::Pebbles), AudioMat::Gravel);
    EXPECT_EQ(AudioMatOfVoxel(VoxelMaterial::Mud), AudioMat::Soil);
    EXPECT_EQ(AudioMatOfVoxel(VoxelMaterial::Snow), AudioMat::Snow);
}

// (#3564) GrassCellSet semantics: delta over a shared base, insert, copy independence, compact.
TEST(GrassCellSet, MembershipDeltaCopyAndCompact) {
    GrassCellSet s;
    EXPECT_TRUE(s.empty());
    s.insert(Int3{ 0, 0, 0 });
    EXPECT_TRUE(s.count(Int3{ 0, 0, 0 }));
    EXPECT_FALSE(s.empty());
    s.set(Int3{ 1, 2, 3 }, true);
    EXPECT_TRUE(s.count(Int3{ 1, 2, 3 }));
    s.set(Int3{ 1, 2, 3 }, false);
    EXPECT_FALSE(s.count(Int3{ 1, 2, 3 }));
    auto base = std::make_shared<std::unordered_set<Int3>>(std::unordered_set<Int3>{ Int3{ 5, 5, 5 } });
    GrassCellSet t; t.base = base;
    t.set(Int3{ 5, 5, 5 }, false);
    EXPECT_FALSE(t.count(Int3{ 5, 5, 5 }));
    EXPECT_EQ(base->count(Int3{ 5, 5, 5 }), 1u); // the shared base is untouched
    GrassCellSet u = t; // the copy takes the delta; later edits of the original do not reach it
    t.set(Int3{ 6, 6, 6 }, true);
    EXPECT_FALSE(u.count(Int3{ 6, 6, 6 }));
    EXPECT_TRUE(t.count(Int3{ 6, 6, 6 }));
    GrassCellSet v;
    v.set(Int3{ 7, 7, 7 }, true);
    v.compact();
    EXPECT_TRUE(v.count(Int3{ 7, 7, 7 }));
    EXPECT_TRUE(v.delta.empty());
    GrassCellSet w = v;
    v.set(Int3{ 8, 8, 8 }, true);
    v.compact(); // compact folds into a fresh base object
    EXPECT_FALSE(w.count(Int3{ 8, 8, 8 }));
    EXPECT_TRUE(v.count(Int3{ 8, 8, 8 }));
    EXPECT_TRUE(w.count(Int3{ 7, 7, 7 }));
}
#endif
