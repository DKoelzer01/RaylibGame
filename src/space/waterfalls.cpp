#include "waterfalls.h"
#include "animclock.h"
#include "audio.h"
#include "devriver.h"
#include "fallstrands.h"
#include "particles.h"
#include "player.h"
#include "rivers.h"
#include "scenetarget.h"
#include "s0sound.h"
#include "s0surface.h"
#include "s0terrain.h"
#include "s0world.h"
#include "scene.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <cstddef>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace {
    // Near the camera a sheet is animated with its foam; beyond kNearRange it is a static sheet (a coarser grid, no foam), out
    // to kFarRange where it fades out over the last fifth (#612: falls popped in at 300 m and showed as bare rock steps
    // beyond). The animation fades out between kNearRange and kStaticRange, so nothing switches at once.
    constexpr float kNearRange = 300.0f;   // m: animated sheets and foam
    constexpr float kStaticRange = 420.0f; // m: fully static from here
    constexpr float kFarRange = 2500.0f;   // m: static sheets drawn this far, fading out from 0.8 of it
    constexpr float kMistRange = 150.0f;   // m: mist and spray emitted this close
    constexpr int kMaxNear = 24, kMaxFar = 96;
    constexpr int kRows = 14, kCols = 6;   // the near sheet's grid (down the fall x across it)
    constexpr int kFarRows = 4, kFarCols = 2;
    constexpr float kThrow = 2.2f;        // m/s: how fast the water leaves the lip (the arc's reach)
    constexpr float kGravity = 9.8f;

    const RiverNetwork* cachedNet = nullptr;
    std::vector<RiverNetwork::Fall> falls;   // the network's, cached
    std::vector<int> near;                   // falls within kFarRange of the camera, nearest first
    std::vector<float> nearDist;             // their distances at the last pick (m)
    double nextPick = 0.0, nextMist = 0.0;
    int drawnLast = 0;
    float cachedRadius = 0.0f; // the planet's
    // (#6029) The old falls that played lately (Waterfalls_Old): sheets last frame, sprays at the last mist, roars picked.
    std::vector<int> oldDrawn, oldSprayed, oldRoared;
    HotShader shader{ "resources/waterfall.vs", "resources/waterfall.fs" };
    bool shaderReady = false;
    int locTime = -1, locSun = -1, locAmbient = -1, locFog = -1, locFogDensity = -1, locView = -1, locFogShell = -1, locS0Sheet = -1;
    int locFallTrial = -1; // (#6033)

    Planetoid* StartBody(Scene& world) { return world.objects.empty() ? nullptr : dynamic_cast<Planetoid*>(world.objects[0].get()); }

    // (#6782) Trickle streaks for the spot: one faces==1 sheet per wet trickle lip, trial only. Mirrors the
    // window's TrickleSheets (s0surface.cpp); the spot has no other path to its trickle lips.
    std::vector<fallstrands::Sheet> TrickleSheets(const s0snap::Snapshot& s, const std::vector<int64_t>& groundUm) {
        if (!fallstrands::TrialOn()) return {};
        const auto lift = [&](int i, int j) {
            const s0snap::Column& c = s.at(i, j);
            return groundUm.empty() ? 0.0f : fallstrands::DrawnLift((float)groundUm[(size_t)j * s.nx + i] * 1e-6f, c.bedM, c.depthM);
        };
        std::vector<fallstrands::Sheet> out;
        for (const s0snap::Drop& d : s.trickle) {
            if (!(d.q > 0 && d.lipDepthM > 0)) continue;
            const bool alongY = d.face == s0snap::kWest || d.face == s0snap::kEast;
            const int sign = d.face == s0snap::kEast || d.face == s0snap::kNorth ? 1 : -1;
            const float faceAt = ((alongY ? d.i : d.j) + (sign > 0 ? 1 : 0)) * s.cellM;
            const float lipZ = d.lipBedM + d.lipDepthM + lift(d.i, d.j);
            const float landZ = std::min(lipZ, d.landM + lift(d.li, d.lj));
            fallstrands::Sheet sh;
            sh.face = d.face;
            sh.faces = 1;
            sh.widthM = s.cellM;
            for (int r = 0; r <= fallstrands::kRows; ++r) {
                const float t = r == 0 ? -1.0f : (float)(r - 1) / (float)(fallstrands::kRows - 1);
                const float flow = t < 0 ? faceAt - sign * fallstrands::kOverlapM
                                         : faceAt + sign * fallstrands::kWallRun * s.cellM * t;
                const float z = t < 0 ? lipZ - fallstrands::LipBend(fallstrands::kOverlapM, d.lipDepthM, s.cellM)
                                      : lipZ + (landZ - lipZ) * t;
                for (int k = 0; k <= 1; ++k) {
                    const float along = ((alongY ? d.j : d.i) + k) * s.cellM;
                    sh.v.push_back(alongY ? fallstrands::Vertex{ flow, along, z } : fallstrands::Vertex{ along, flow, z });
                    sh.fallen.push_back(std::max(0.0f, lipZ - z));
                }
            }
            const s0snap::Column& water = s.at(d.i, d.j);
            sh.depth = { d.lipDepthM, d.lipDepthM };
            sh.velX = { water.velX, water.velX };
            sh.velY = { water.velY, water.velY };
            sh.lipColumn = { { d.i, d.j } };
            sh.lips = { fallstrands::LipKey(d.i, d.j, d.face) };
            sh.band.assign(fallstrands::kBandAtM.size() * 2, landZ);
            for (int r = 0; r <= fallstrands::kRows; ++r)
                for (int k = 0; k <= 1; ++k) {
                    const auto& a = sh.v[(size_t)std::max(0, r - 1) * 2 + k];
                    const auto& b = sh.v[(size_t)std::min(fallstrands::kRows, r + 1) * 2 + k];
                    const float ahead = sign * (alongY ? b.x - a.x : b.y - a.y), rise = b.z - a.z, len = std::hypot(ahead, rise);
                    const float o = len > 0 ? -rise / len * sign : 0.0f, up = len > 0 ? ahead / len : 1.0f;
                    sh.n.push_back(alongY ? fallstrands::Vertex{ o, 0.0f, up } : fallstrands::Vertex{ 0.0f, o, up });
                }
            sh.dropM = sh.fallen.back();
            sh.foot = { 0.5f * (sh.v[(size_t)fallstrands::kRows * 2].x + sh.v[(size_t)fallstrands::kRows * 2 + 1].x),
                        0.5f * (sh.v[(size_t)fallstrands::kRows * 2].y + sh.v[(size_t)fallstrands::kRows * 2 + 1].y), landZ };
            out.push_back(std::move(sh));
        }
        return out;
    }

    // A fall's frame (body-local): up at the lip, downstream along the ground, across the river.
    struct Frame { DVec3 lip; Vector3 up, down, across; float width, drop, pool; }; // pool: the plunge pool's radius (m; 0 none)
    Frame FrameOf(const PlanetField& pf, const RiverNetwork::Fall& f) {
        Frame fr;
        fr.up = f.lip;
        fr.lip = DVec3(f.lip) * (double)(pf.radius + f.top);
        fr.down = Vector3Normalize(Vector3Subtract(f.down, Vector3Scale(fr.up, Vector3DotProduct(f.down, fr.up))));
        fr.across = Vector3Normalize(Vector3CrossProduct(fr.up, fr.down));
        fr.width = std::max(1.2f, 1.8f * f.halfWidth);
        fr.drop = f.drop;
        fr.pool = f.poolRadius;
        return fr;
    }
    // How big the fall's effects are (#614: a small fall made mist and foam as big as a large one): the water's power, by
    // its drop and its width (the flow), 0 for a 2 m drop of a 1 m stream .. 1 for a 20 m drop of a 14 m-wide river.
    float PowerOf(const Frame& fr) {
        return std::clamp(sqrtf(std::max(0.0f, fr.drop - 1.0f) / 19.0f * std::min(fr.width, 14.0f) / 14.0f), 0.0f, 1.0f);
    }
    // A point of the sheet (body-local): s from the lip (0) to the pool (1), a from one bank (-0.5) to the other (0.5).
    DVec3 SheetPoint(const Frame& fr, float s, float a) {
        const float fallen = fr.drop * s;
        const float out = -0.4f + kThrow * sqrtf(2.0f * fallen / kGravity); // starts a little behind the lip: over its water
        const float half = fr.width * (1.0f + 0.25f * s);                     // the sheet spreads a little as it falls
        return fr.lip + DVec3(Vector3Add(Vector3Add(Vector3Scale(fr.down, out), Vector3Scale(fr.up, -fallen)), Vector3Scale(fr.across, a * half)));
    }

    // White water where a sheet meets the pool: a foam disc on the lower water, sized by the fall's power (#614). Vertices
    // for the falls' shader, inside rlBegin(RL_TRIANGLES). Where the fall has a plunge pool (#641), the foam covers the
    // bowl's middle (0.7 x its radius) instead. reach scales the radius.
    void PutFoam(Scene& world, const Planetoid& p, const Frame& fr, const DVec3& foot, unsigned char g8, unsigned char b8, float reach = 1.0f) {
        const float rad = reach * (fr.pool > 0.0f ? 0.7f * fr.pool : std::min(fr.width * 0.85f, 0.5f * fr.width + 0.3f * fr.drop)) * (0.45f + 0.55f * PowerOf(fr));
        auto toRender = [&](const DVec3& local) { return (p.toWorldD(local) - world.renderOrigin).toFloat(); };
        const DVec3 at = foot + DVec3(Vector3Scale(fr.up, 0.06f));
        const Vector3 ctr = toRender(at), upW = p.dirToWorld(fr.up);
        constexpr int kSeg = 16;
        for (int k = 0; k < kSeg; ++k) {
            const float a0 = 2.0f * PI * k / kSeg, a1 = 2.0f * PI * (k + 1) / kSeg;
            const Vector3 e0 = toRender(at + DVec3(Vector3Add(Vector3Scale(fr.down, cosf(a0) * rad), Vector3Scale(fr.across, sinf(a0) * rad))));
            const Vector3 e1 = toRender(at + DVec3(Vector3Add(Vector3Scale(fr.down, cosf(a1) * rad), Vector3Scale(fr.across, sinf(a1) * rad))));
            const Vector3 v[3] = { ctr, e0, e1 };
            const float uu[3] = { 0.5f, 0.5f + 0.5f * cosf(a0), 0.5f + 0.5f * cosf(a1) }, vv[3] = { 0.5f, 0.5f + 0.5f * sinf(a0), 0.5f + 0.5f * sinf(a1) };
            for (int j = 0; j < 3; ++j) {
                rlColor4ub(255, g8, b8, 0);
                rlNormal3f(upW.x, upW.y, upW.z);
                rlTexCoord2f(uu[j], vv[j]);
                rlVertex3f(v[j].x, v[j].y, v[j].z);
            }
        }
    }

    // Mist rising from the pool and spray thrown off it at a fall's foot, scaled by the fall's power (#614): a small fall
    // gets a little spray and a wisp of mist, a big one a cloud.
    void EmitFootSpray(Planetoid& p, const Frame& fr, Vector3 footL) {
        const float power = PowerOf(fr);
        if (power > 0.15f && GetRandomValue(0, 99) < (int)(100.0f * std::min(1.0f, power * 1.6f))) {
            ParticleBurst mist;
            mist.kind = ParticleKind::Smoke; mist.color = { 236, 242, 248, (unsigned char)(30 + 40 * power) };
            mist.count = 1 + (int)(power * fr.width / 6.0f); mist.size = 0.3f + 2.2f * power; mist.life = 1.0f + 1.4f * power;
            mist.speed = 0.25f + 0.04f * fr.drop * power; mist.spread = 0.9f; mist.dir = fr.up;
            Particles_Emit(p, Vector3Add(footL, Vector3Scale(fr.across, ((float)GetRandomValue(-50, 50) / 100.0f) * fr.width)), mist);
        }
        ParticleBurst spray;
        spray.kind = ParticleKind::Splash; spray.color = { 220, 235, 245, 200 };
        spray.count = 1 + (int)(2.0f * power + fr.width / 10.0f); spray.size = 0.035f + 0.03f * power; spray.life = 0.4f + 0.4f * power;
        spray.speed = 0.8f + 0.12f * std::min(fr.drop, 20.0f) * (0.4f + 0.6f * power); spray.spread = 0.7f;
        spray.dir = Vector3Normalize(Vector3Add(fr.up, Vector3Scale(fr.down, 0.6f)));
        Particles_Emit(p, footL, spray);
    }
}

namespace { constexpr int kSounding = 3; int soundEm[kSounding] = { -1, -1, -1 }; } // (#1242) the falls' sound emitters

// The falls' shader with this frame's light, fog and clock, for the river's sheets and S0's. False: not loaded.
namespace {
    bool BindFallShader(Scene& world) {
        if (shader.reloadIfChanged(!shaderReady) || !shaderReady) {
            shaderReady = shader.shader.id > 0;
            locTime = GetShaderLocation(shader.shader, "time");
            locSun = GetShaderLocation(shader.shader, "sunDir");
            locAmbient = GetShaderLocation(shader.shader, "ambient");
            locFog = GetShaderLocation(shader.shader, "fogColor");
            locFogDensity = GetShaderLocation(shader.shader, "fogDensity");
            locView = GetShaderLocation(shader.shader, "viewPos");
            locFogShell = GetShaderLocation(shader.shader, "fogShell");
            locS0Sheet = GetShaderLocation(shader.shader, "s0Sheet");
            locFallTrial = GetShaderLocation(shader.shader, "fallTrial");
        }
        if (!shaderReady) return false;
        const float t = WrappedClock(GameClock(), kWaterfallClockPeriod); // paused with the game (#511)
        SetShaderValue(shader.shader, locTime, &t, SHADER_UNIFORM_FLOAT);
        SetShaderValue(shader.shader, locSun, &world.frameSun, SHADER_UNIFORM_VEC3);
        SetShaderValue(shader.shader, locAmbient, &world.frameAmbient, SHADER_UNIFORM_VEC3);
        SetShaderValue(shader.shader, locFog, &world.frameFog, SHADER_UNIFORM_VEC3);
        SetShaderValue(shader.shader, locFogDensity, &world.frameFogDensity, SHADER_UNIFORM_FLOAT);
        SetShaderValue(shader.shader, locView, &world.camera.position, SHADER_UNIFORM_VEC3);
        SetShaderValue(shader.shader, locFogShell, &world.frameFogShell, SHADER_UNIFORM_VEC4);
        const int s0 = 0;
        SetShaderValue(shader.shader, locS0Sheet, &s0, SHADER_UNIFORM_INT);
        SetShaderValue(shader.shader, locFallTrial, &s0, SHADER_UNIFORM_INT);
        if (world.frameSkyHaze) world.frameSkyHaze(shader.shader);
        return true;
    }
}

// (#5756) The S0 spot's falls: the old sheet's material (waterfall.fs) on the geometry of its snapshot (fallstrands), with
// (#6014) the river's water under it (s0surface.h), so it only fades in white as it falls; with a foam band and spray at the foot. Drawn under S0 (s0world::DrawOn).
namespace {
    constexpr float kFootFadeM = 0.8f;  // the sheet's opacity goes to 0 over this height down to the pool
    constexpr float kTrialFootM = 1.6f; // (#6033) GUESS: the trial's sheet churns into dense white over this height (waterfall.fs)
    constexpr float kBandEndM = 0.5f;   // (#6014) the foot's foam band goes this far past the sheet's two ends, fading
    constexpr float kBandLiftM = 0.07f; // over the pool's ripples
    constexpr float kBoilM = 0.8f;      // the boil at the foot stands at most this high (GUESS)
    constexpr float kOffM = 0.03f;      // (#6014) the sheet stands this far off the water under it (s0surface.h): no z-fight
    struct S0Vertex { DVec3 pos; Vector3 n; float u, v, frac, soft, edge; float flow, lipSpeed; unsigned char wide; }; // n: body-local
    struct S0Fall { Frame fr; std::vector<DVec3> band; size_t end; }; // one sheet: s0Verts up to end (triangles), body-local
    std::vector<S0Vertex> s0Verts;
    std::vector<S0Fall> s0Falls;
    uint64_t s0Generation = 0;            // of the s0surface::Source whose tick s0Verts holds; 0: none
    int64_t s0Tick = -1;
    uint64_t s0Serial = 0;                // (#5985) of the window mesh whose sheets s0Verts holds; 0: none
    int s0WindowDrawn = 0;                // window sheets drawn last frame
    int s0Logged[3] = { -1, -1, -1 };     // drops, sheets, triangles last logged
    std::vector<fallstrands::Sheet> s0Sheets;
    fallstrands::Landed s0Landed;
    std::vector<int> s0Held;              // falls (indices into `falls`) S0 holds now, for the log

    // (#6033) The trial's sheets: rlgl's batch has no room for the lip's flow, so they go through their own vertex array,
    // filled each frame in render space (attributes: position, uv, normal, colour, flow).
    struct TrialVertex { float pos[3], uv[2], n[3]; unsigned char color[4]; float flow[2]; };
    std::vector<TrialVertex> trialVerts;
    unsigned int trialVao = 0, trialVbo = 0, trialProgram = 0;
    size_t trialCap = 0;
    // The shader's pattern, baked once: waterfall.fs reads 3 texels a pixel where summing the octaves there took 9 (the
    // UHD 630's budget). The tile repeats every kTileM metres across and kTileS seconds of release time (a divisor of
    // kWaterfallClockPeriod); the row, over kRowM metres of lip, bends the tile so that the repeat does not show.
    unsigned int trialTile = 0, trialRow = 0;
    constexpr int kTileW = 1024, kTileH = 512, kRowW = 1024;
    constexpr float kTileM = 32.0f, kTileS = 8.0f, kRowM = 128.0f; // waterfall.fs has the same three
    constexpr int kTileUnit = 8, kRowUnit = 9;                     // texture units
    constexpr float kTrialBeforeM = 1.0f; // the trial's sheet starts this far before the lip

    // Value noise 0..1 on a lattice of nx x ny cells that wraps, at (u, v) in [0, 1) of it.
    float PeriodicNoise(float u, float v, int nx, int ny, uint32_t seed) {
        const float x = u * (float)nx, y = v * (float)ny;
        const int ix = (int)x, iy = (int)y;
        float fx = x - (float)ix, fy = y - (float)iy;
        fx = fx * fx * (3.0f - 2.0f * fx);
        fy = fy * fy * (3.0f - 2.0f * fy);
        const auto cell = [&](int i, int j) {
            uint32_t h = (uint32_t)(i % nx) * 73856093u ^ (uint32_t)(j % ny) * 19349663u ^ seed * 83492791u;
            h = (h ^ (h >> 13u)) * 1274126177u;
            return (float)((h ^ (h >> 16u)) & 0xffffu) / 65535.0f;
        };
        const float a = cell(ix, iy) + (cell(ix + 1, iy) - cell(ix, iy)) * fx;
        const float b = cell(ix, iy + 1) + (cell(ix + 1, iy + 1) - cell(ix, iy + 1)) * fx;
        return a + (b - a) * fy;
    }

    unsigned char Byte(float v) { return (unsigned char)(std::clamp(v, 0.0f, 1.0f) * 255.0f + 0.5f); }

    // Cells across the tile and over its time: many thin streams that come and go, gaps that open and close, two finer
    // ones; `wobble` moves them all a little sideways on the way down and tears their edges. The second channel is narrow
    // long streaks (about 8 cm by 2 m at the foot), which vary the white's brightness and cut the gaps' ends.
    std::vector<unsigned char> BakeTrialTile() {
        std::vector<unsigned char> px((size_t)kTileW * kTileH * 2);
        for (int j = 0; j < kTileH; ++j)
            for (int i = 0; i < kTileW; ++i) {
                const float v = ((float)j + 0.5f) / kTileH;
                float u = ((float)i + 0.5f) / kTileW;
                const float torn = 0.14f * (PeriodicNoise(u, v, 210, 72, 10) - 0.5f);
                u += (0.35f * (PeriodicNoise(u, v, 29, 16, 1) - 0.5f) + torn) / kTileM + 1.0f;
                u -= std::floor(u);
                const float thin = PeriodicNoise(u, v, 86, 8, 2), big = PeriodicNoise(u, v, 35, 12, 3);
                const float mid = PeriodicNoise(u, v, 102, 24, 4), fine = PeriodicNoise(u, v, 352, 104, 5);
                px[((size_t)j * kTileW + i) * 2] = Byte((0.2f * thin + 0.2f * big + 0.18f * mid + 0.12f * fine) / 0.7f);
                px[((size_t)j * kTileW + i) * 2 + 1] = Byte(0.5f + 0.75f * (PeriodicNoise(u, v, 416, 24, 11) - 0.5f) + 0.5f * (PeriodicNoise(u, v, 196, 40, 12) - 0.5f));
            }
        return px;
    }

    // Along the lip: r the tile's sideways bend (uneven spacing), g a stream's own speed and brightness, b the few broad
    // streams, which stay where they are.
    std::vector<unsigned char> BakeTrialRow() {
        std::vector<unsigned char> px((size_t)kRowW * 4);
        for (int i = 0; i < kRowW; ++i) {
            const float u = ((float)i + 0.5f) / kRowW;
            const float bend = 1.8f * (PeriodicNoise(u, 0.0f, 32, 1, 6) - 0.5f) + 0.7f * (PeriodicNoise(u, 0.0f, 64, 1, 7) - 0.5f);
            px[(size_t)i * 4] = Byte(0.5f + bend / 2.5f);
            px[(size_t)i * 4 + 1] = Byte(PeriodicNoise(u, 0.0f, 128, 1, 8));
            px[(size_t)i * 4 + 2] = Byte(PeriodicNoise(u, 0.0f, 58, 1, 9));
            px[(size_t)i * 4 + 3] = 255;
        }
        return px;
    }

    void BindTrialNoise() {
        if (!trialTile) {
            const std::vector<unsigned char> tile = BakeTrialTile(), row = BakeTrialRow();
            trialTile = rlLoadTexture(tile.data(), kTileW, kTileH, RL_PIXELFORMAT_UNCOMPRESSED_GRAY_ALPHA, 1);
            trialRow = rlLoadTexture(row.data(), kRowW, 1, RL_PIXELFORMAT_UNCOMPRESSED_R8G8B8A8, 1);
            int mips = 1; // far off, the fine octaves average out instead of sparkling
            rlGenTextureMipmaps(trialTile, kTileW, kTileH, RL_PIXELFORMAT_UNCOMPRESSED_GRAY_ALPHA, &mips);
            for (const unsigned int id : { trialTile, trialRow }) {
                rlTextureParameters(id, RL_TEXTURE_WRAP_S, RL_TEXTURE_WRAP_REPEAT);
                rlTextureParameters(id, RL_TEXTURE_WRAP_T, RL_TEXTURE_WRAP_REPEAT);
                rlTextureParameters(id, RL_TEXTURE_MIN_FILTER, id == trialTile ? RL_TEXTURE_FILTER_MIP_LINEAR : RL_TEXTURE_FILTER_LINEAR);
                rlTextureParameters(id, RL_TEXTURE_MAG_FILTER, RL_TEXTURE_FILTER_LINEAR);
            }
        }
        rlActiveTextureSlot(kTileUnit);
        rlEnableTexture(trialTile);
        rlActiveTextureSlot(kRowUnit);
        rlEnableTexture(trialRow);
        rlActiveTextureSlot(0);
        SetShaderValue(shader.shader, GetShaderLocation(shader.shader, "fallTile"), &kTileUnit, SHADER_UNIFORM_INT);
        SetShaderValue(shader.shader, GetShaderLocation(shader.shader, "fallRow"), &kRowUnit, SHADER_UNIFORM_INT);
    }

    void FreeTrialBuffers() {
        if (trialVbo) rlUnloadVertexBuffer(trialVbo);
        if (trialVao) rlUnloadVertexArray(trialVao);
        trialVao = trialVbo = trialProgram = 0;
        trialCap = 0;
    }

    // Fills the vertex array with trialVerts. False: this shader or GL cannot, and the sheets go the usual way.
    bool UploadTrial() {
        const unsigned int program = shader.shader.id;
        if (trialVerts.size() > trialCap || program != trialProgram) {
            const size_t cap = std::max(trialVerts.size() * 2, trialCap);
            FreeTrialBuffers();
            const char* names[5] = { "vertexPosition", "vertexTexCoord", "vertexNormal", "vertexColor", "vertexFlow" };
            int loc[5];
            for (int i = 0; i < 5; ++i)
                if ((loc[i] = rlGetLocationAttrib(program, names[i])) < 0) return false;
            trialVao = rlLoadVertexArray();
            if (!rlEnableVertexArray(trialVao)) return false;
            trialVbo = rlLoadVertexBuffer(nullptr, (int)(cap * sizeof(TrialVertex)), true);
            const int stride = (int)sizeof(TrialVertex);
            const int comps[5] = { 3, 2, 3, 4, 2 };
            const size_t at[5] = { offsetof(TrialVertex, pos), offsetof(TrialVertex, uv), offsetof(TrialVertex, n),
                                   offsetof(TrialVertex, color), offsetof(TrialVertex, flow) };
            for (int i = 0; i < 5; ++i) {
                rlSetVertexAttribute(loc[i], comps[i], i == 3 ? RL_UNSIGNED_BYTE : RL_FLOAT, i == 3, stride, (int)at[i]);
                rlEnableVertexAttribute(loc[i]);
            }
            rlDisableVertexArray();
            trialCap = cap;
            trialProgram = program;
        }
        rlUpdateVertexBuffer(trialVbo, trialVerts.data(), (int)(trialVerts.size() * sizeof(TrialVertex)), 0);
        return true;
    }

    void ForgetS0Falls() {
        FreeTrialBuffers();
        if (trialTile) rlUnloadTexture(trialTile);
        if (trialRow) rlUnloadTexture(trialRow);
        trialTile = trialRow = 0;
        s0Generation = 0; s0Tick = -1; s0Serial = 0; s0Verts.clear(); s0Falls.clear(); s0Sheets.clear(); s0Landed.clear();
    }

    // (#6029) True: S0 holds the water at this fall's lip, in the test spot's box (while S0's falls are drawn) or in the
    // walking window while it stands in for the old water (s0world::CoverNow). Then none of the old fall plays (sheet, foam
    // disc, spray, mist, roar), whether S0 has water there or not. DrawS0Falls draws S0's sheets in their place.
    bool S0HoldsFall(int i, const Planetoid& body, const PlanetField& pf) {
        const RiverNetwork::Fall& f = falls[i];
        const bool holds = s0sound::Holds(body, pf, Vector3Scale(f.lip, pf.radius + f.top));
        const auto was = std::find(s0Held.begin(), s0Held.end(), i);
        if (holds != (was != s0Held.end())) {
            if (holds) s0Held.push_back(i);
            else s0Held.erase(was);
            printf("s0falls: old sheet %s for fall %d (drop %.1f m)\n", holds ? "off" : "back", i, f.drop);
        }
        return holds;
    }

    // One lip column's water for a vertex: flow is the column's depth in metres, lipSpeed the magnitude of the
    // velocity along the face's flow axis (x for West/East faces, y otherwise; velX/velY are grid-axis velocities).
    struct S0ColumnFlow { float flow, lipSpeed; };
    S0ColumnFlow S0ColumnFlowOf(const fallstrands::Sheet& sh, bool alongY, int k) {
        return { sh.depth[k], std::fabs(alongY ? sh.velX[k] : sh.velY[k]) };
    }

    // The vertices of `sheets`, built on src's snapshot.
    void RebuildS0Falls(const s0surface::Source& src, const std::vector<fallstrands::Sheet>& sheets) {
        const s0snap::Snapshot& snap = *src.snap;
        auto local = [&](const fallstrands::Vertex& v) { return s0surface::Local(src, v.x, v.y, v.z); };
        s0Verts.clear();
        s0Falls.clear();
        for (const fallstrands::Sheet& sh : sheets) {
            if (sh.covered) continue; // (#6033)
            const int n = sh.faces;
            const bool alongY = sh.face == s0snap::kWest || sh.face == s0snap::kEast;
            Frame fr{};
            fr.up = src.up;
            fr.down = Vector3Scale(alongY ? src.east : src.north, sh.face == s0snap::kEast || sh.face == s0snap::kNorth ? 1.0f : -1.0f);
            fr.across = alongY ? src.north : src.east;
            fr.width = sh.widthM;
            fr.drop = sh.dropM;
            const bool trial = fallstrands::TrialSheet(sh); // (#6033)
            // which way u runs against cross(up, down), for the trial's parallax (waterfall.vs): its sign goes with the speed
            const float hand = Vector3DotProduct(Vector3CrossProduct(fr.up, fr.down), fr.across) < 0 ? -1.0f : 1.0f;
            const fallstrands::Vertex& foot = sh.foot; // on S0's pool, which is what is drawn there (s0surface.h)
            float depth = 0;
            for (float d : sh.depth) depth += d / (float)sh.depth.size();
            // wide: 128 + the faces (at most 31) + 32 * the lip's mean depth in steps of 0.2 m (waterfall.fs)
            const unsigned char wide = (unsigned char)(128 + std::min(n, 31) + 32 * std::clamp((int)(depth / 0.2f), 0, 3));
            auto put = [&](int r, int k) {
                const size_t q = (size_t)r * (n + 1) + k;
                // the sheet fades out into the foam instead of being cut by the water's plane; the trial's gets the height
                const float soft = std::clamp((sh.v[q].z - foot.z) / (trial ? kTrialFootM : kFootFadeM), 0.0f, 1.0f);
                const Vector3 out = Vector3Add(Vector3Add(Vector3Scale(src.east, sh.n[q].x), Vector3Scale(src.north, sh.n[q].y)),
                                               Vector3Scale(src.up, sh.n[q].z));
                // u: metres across from the first face's end; edge: 0 .. 1 from one side to the other (waterfall.fs)
                const S0ColumnFlow col = S0ColumnFlowOf(sh, alongY, k);
                // (#6033) the trial's row 0, behind the lip, has the metres before it as a negative fall
                const float fallen = trial && r == 0 ? -fallstrands::kOverlapM : sh.fallen[q];
                s0Verts.push_back({ local(sh.v[q]) + DVec3(Vector3Scale(out, kOffM)), out, k * snap.cellM, fallen,
                                    std::clamp(sh.fallen[q] / std::max(sh.dropM, 0.1f), 0.0f, 1.0f), soft,
                                    (float)k / n, trial ? col.flow : -1.0f, std::copysign(std::max(col.lipSpeed, 0.001f), hand),
                                    wide }); // -1: the old look (waterfall.fs)
            };
            for (int r = 0; r < fallstrands::kRows; ++r)
                for (int k = 0; k < n; ++k) {
                    put(r, k); put(r, k + 1); put(r + 1, k + 1);
                    put(r, k); put(r + 1, k + 1); put(r + 1, k);
                }
            // (#6033) the trial's white starts kTrialBeforeM before the lip: a strip from there to row 0, on the river
            if (trial) {
                auto back = [&](int k) {
                    S0Vertex v;
                    put(0, k);
                    v = s0Verts.back();
                    s0Verts.pop_back();
                    const float rise = fallstrands::LipBend(fallstrands::kOverlapM, sh.depth[k], snap.cellM) -
                                       fallstrands::LipBend(kTrialBeforeM, sh.depth[k], snap.cellM);
                    v.pos = v.pos + DVec3(Vector3Add(Vector3Scale(fr.down, fallstrands::kOverlapM - kTrialBeforeM), Vector3Scale(fr.up, rise)));
                    v.v = -kTrialBeforeM;
                    return v;
                };
                for (int k = 0; k < n; ++k) {
                    const S0Vertex a = back(k), b = back(k + 1);
                    s0Verts.push_back(a); s0Verts.push_back(b); put(0, k + 1);
                    s0Verts.push_back(a); put(0, k + 1); put(0, k);
                }
            }
            std::vector<DVec3> band; // (fallstrands::Sheet::band) its points
            for (size_t m = 0; m < fallstrands::kBandAtM.size(); ++m)
                for (int k = 0; k <= n; ++k) {
                    const fallstrands::Vertex& v = sh.v[(size_t)fallstrands::kRows * (n + 1) + k];
                    const DVec3 at = local({ v.x, v.y, sh.band[m * (n + 1) + k] });
                    band.push_back(at + DVec3(Vector3Scale(fr.down, fallstrands::kBandAtM[m])));
                }
            s0Falls.push_back({ fr, std::move(band), s0Verts.size() });
        }
        const int now[3] = { (int)snap.drop.size(), (int)sheets.size(), (int)s0Verts.size() / 3 }; // drops: the spot's
        if (now[0] != s0Logged[0] || now[1] != s0Logged[1] || now[2] != s0Logged[2]) {
            std::copy(now, now + 3, s0Logged);
            printf("s0falls: tick %lld, drops %d, sheets %d, triangles %d\n", (long long)snap.tick, now[0], now[1], now[2]);
        }
    }

    // (#6014) The churned water where a sheet lands: one band along its whole foot, lying on the pool (waterfall.fs
    // breaks it up and fades it outwards). uv: metres along the foot and out from the inner edge; b fades the ends.
    void PutFootBand(Scene& world, const Planetoid& p, const S0Fall& fall) {
        constexpr int kRowsOut = (int)fallstrands::kBandAtM.size();
        const int n = (int)fall.band.size() / kRowsOut - 1;
        const float cell = fall.fr.width / (float)n, back = fallstrands::kBandAtM[0];
        const DVec3 end = DVec3(Vector3Scale(Vector3Normalize((fall.band[n] - fall.band[0]).toFloat()), kBandEndM));
        const Vector3 upW = p.dirToWorld(fall.fr.up);
        auto put = [&](int k, int m) { // k in -1 .. n + 1: the two outermost are past the ends
            const DVec3* row = &fall.band[(size_t)m * (n + 1)];
            const DVec3 at = (k < 0 ? row[0] - end : k > n ? row[n] + end : row[k]) + DVec3(Vector3Scale(fall.fr.up, kBandLiftM));
            const Vector3 q = (p.toWorldD(at) - world.renderOrigin).toFloat();
            rlColor4ub(0, 255, k < 0 || k > n ? 0 : 255, 0); // r 0: the flat band
            rlNormal3f(upW.x, upW.y, upW.z);
            rlTexCoord2f(k < 0 ? -kBandEndM : k > n ? n * cell + kBandEndM : k * cell, fallstrands::kBandAtM[m] - back);
            rlVertex3f(q.x, q.y, q.z);
        };
        for (int m = 0; m + 1 < kRowsOut; ++m)
            for (int k = -1; k <= n; ++k) {
                put(k, m); put(k + 1, m); put(k + 1, m + 1);
                put(k, m); put(k + 1, m + 1); put(k, m + 1);
            }
        // the boil: from the pool 0.7 m out up against the sheet's foot (r 255, uv.y 0 .. 1 upwards), so that the foot
        // is churned from a low eye too, where the flat band is a few pixels
        auto boil = [&](int k, int top) {
            const DVec3* row = &fall.band[(size_t)(top ? 0 : 1) * (n + 1)];
            const DVec3 at = (k < 0 ? row[0] - end : k > n ? row[n] + end : row[k]) +
                             DVec3(Vector3Scale(fall.fr.up, kBandLiftM + (top ? kBoilM : 0.0f)));
            const Vector3 q = (p.toWorldD(at) - world.renderOrigin).toFloat();
            rlColor4ub(255, 255, k < 0 || k > n ? 0 : 255, 0);
            rlNormal3f(upW.x, upW.y, upW.z);
            rlTexCoord2f(k < 0 ? -kBandEndM : k > n ? n * cell + kBandEndM : k * cell, (float)top);
            rlVertex3f(q.x, q.y, q.z);
        };
        for (int k = -1; k <= n; ++k) {
            boil(k, 0); boil(k + 1, 0); boil(k + 1, 1);
            boil(k, 0); boil(k + 1, 1); boil(k, 1);
        }
    }

    void DrawS0Falls(Scene& world) {
        s0WindowDrawn = 0;
        if (!s0world::DrawOn()) return;
        const s0surface::Source spot = s0surface::SpotSource();
        Planetoid* p = StartBody(world);
        const PlanetField* pf = p ? dynamic_cast<const PlanetField*>(p->field.get()) : nullptr;
        if (!pf) { ForgetS0Falls(); return; }
        bool window = false;
        if (spot.snap && pf->terrainSeed() == s0terrain::kFieldSeed) { // as s0surface::Pass: the spot, else the window
            if (spot.generation != s0Generation || spot.tick != s0Tick) {
                static const std::vector<int64_t> none;
                if (spot.generation != s0Generation) s0Landed.clear();
                s0Generation = spot.generation;
                s0Tick = spot.tick;
                s0Serial = 0;
                const fallstrands::GroundAt ground = // (#6014) as the surface's (s0surface::Pass)
                    s0surface::DrawnGround(spot, std::dynamic_pointer_cast<const PlanetField>(p->field), p->edits);
                s0Sheets = fallstrands::Build(*spot.snap, spot.groundUm ? *spot.groundUm : none, s0Landed, nullptr, &ground);
                const auto streaks = TrickleSheets(*spot.snap, spot.groundUm ? *spot.groundUm : none);
                s0Sheets.insert(s0Sheets.end(), streaks.begin(), streaks.end());
                RebuildS0Falls(spot, s0Sheets);
            }
        } else { // (#5985) the walking window's, with its surface and only while that stands in for the old water
            const s0surface::Falls f = s0surface::WindowFalls();
            s0world::Cover cover;
            if (!f.sheets || f.body != (uint64_t)p->id || !s0world::CoverNow(*p, cover)) { ForgetS0Falls(); return; }
            window = true;
            if (f.serial != s0Serial) {
                s0Serial = f.serial;
                s0Generation = 0;
                s0Tick = -1;
                RebuildS0Falls(f.src, *f.sheets);
            }
        }
        if (s0Falls.empty() || !BindFallShader(world)) return;
        rlDrawRenderBatchActive();
        rlDisableBackfaceCulling();
        rlDisableDepthMask(); // translucent: tested against the ground, writes no depth
        const int s0 = 1, trial = fallstrands::TrialOn() ? 1 : 0;
        SetShaderValue(shader.shader, locS0Sheet, &s0, SHADER_UNIFORM_INT);
        SetShaderValue(shader.shader, locFallTrial, &trial, SHADER_UNIFORM_INT);
        bool vao = false; // (#6033)
        if (trial) {
            BindTrialNoise();
            const Vector3 up = p->dirToWorld(s0Falls.front().fr.up);
            SetShaderValue(shader.shader, GetShaderLocation(shader.shader, "fallUp"), &up, SHADER_UNIFORM_VEC3);
            trialVerts.clear();
            for (const S0Vertex& v : s0Verts) {
                const Vector3 n = p->dirToWorld(v.n);
                const Vector3 q = (p->toWorldD(v.pos) - world.renderOrigin).toFloat();
                trialVerts.push_back({ { q.x, q.y, q.z }, { v.u, v.v }, { n.x, n.y, n.z },
                                       { (unsigned char)(255.0f * v.frac), (unsigned char)(255.0f * v.soft),
                                         (unsigned char)(255.0f * v.edge), v.wide },
                                       { v.flow, v.lipSpeed } });
            }
            vao = UploadTrial();
            if (vao) SceneTarget_ClearCoverage(); // before the sheets write theirs (below)
        }
        BeginShaderMode(shader.shader);
        rlBegin(RL_TRIANGLES);
        size_t at = 0;
        for (const S0Fall& fall : s0Falls) {
            if (vao) { // (#6033) this fall's sheet from the vertex array, then its foot band from the batch, in order
                rlEnd();
                rlDrawRenderBatchActive();
                // the sheet writes its opacity into the frame's alpha, the translucent coverage (as glass does): contact
                // shadows and AO are worked out from the depth afterwards, and without it those of the lip's ground behind
                // were painted over the sheet as a dotted dark line. Before the binds: a change of blend mode drops them.
                rlSetBlendFactorsSeparate(RL_SRC_ALPHA, RL_ONE_MINUS_SRC_ALPHA, RL_ONE, RL_ONE_MINUS_SRC_ALPHA, RL_FUNC_ADD, RL_FUNC_ADD);
                rlSetBlendMode(RL_BLEND_CUSTOM_SEPARATE);
                rlEnableShader(shader.shader.id);
                rlSetUniformMatrix(shader.shader.locs[SHADER_LOC_MATRIX_MVP], MatrixMultiply(rlGetMatrixModelview(), rlGetMatrixProjection()));
                rlEnableVertexArray(trialVao);
                rlDrawVertexArray((int)at, (int)(fall.end - at));
                rlDisableVertexArray();
                rlSetBlendMode(RL_BLEND_ALPHA);
                rlBegin(RL_TRIANGLES);
                at = fall.end;
            }
            for (; at < fall.end; ++at) {
                const S0Vertex& v = s0Verts[at];
                const Vector3 n = p->dirToWorld(v.n);
                const Vector3 q = (p->toWorldD(v.pos) - world.renderOrigin).toFloat();
                // r the fraction fallen and g opacity, as the old sheet; b: across the sheet (s0Sheet)
                rlColor4ub((unsigned char)(255.0f * v.frac), (unsigned char)(255.0f * v.soft), (unsigned char)(255.0f * v.edge), v.wide);
                rlNormal3f(n.x, n.y, n.z);
                rlTexCoord2f(v.u, v.v);
                rlVertex3f(q.x, q.y, q.z);
            }
            PutFootBand(world, *p, fall);
            ++drawnLast;
            s0WindowDrawn += window;
        }
        rlEnd();
        EndShaderMode();
        rlEnableDepthMask();
        rlEnableBackfaceCulling();
        if (vao) SceneTarget_HoldCoverage(true); // what onDraw3D draws after this is opaque: its alpha is not coverage
    }
}

void Waterfalls_Reset() {
    ForgetS0Falls(); s0Held.clear(); std::fill(s0Logged, s0Logged + 3, -1);
    oldDrawn.clear(); oldSprayed.clear(); oldRoared.clear();
    cachedNet = nullptr; falls.clear(); near.clear(); nearDist.clear(); drawnLast = 0;
    for (int& e : soundEm) { Audio_EmitterDestroy(e); e = -1; }
    s0sound::Reset();
}
int Waterfalls_Visible() { return drawnLast; }
int Waterfalls_WindowSheets() { return s0WindowDrawn; }

WaterfallOld Waterfalls_Old(Vector3 dir, float reachM) {
    const Vector3 at = Vector3Normalize(dir);
    auto count = [&](const std::vector<int>& v) {
        return (int)std::count_if(v.begin(), v.end(), [&](int i) { return Vector3Distance(falls[i].lip, at) * cachedRadius <= reachM; });
    };
    return { count(oldDrawn), count(oldSprayed), count(oldRoared) };
}

void Waterfalls_Update(Scene& world, float dt) {
    static const bool off = getenv("RAYLIBGAME_WATERFALLS") && getenv("RAYLIBGAME_WATERFALLS")[0] == '0'; // A/B
    if (off) { near.clear(); return; }
    s0sound::Update(world, dt); // (#6031) S0's own falls
    Planetoid* p = StartBody(world);
    const PlanetField* pf = p ? dynamic_cast<const PlanetField*>(p->field.get()) : nullptr;
    const RiverNetwork* net = pf ? pf->rivers() : nullptr;
    if (!net) { near.clear(); return; }
    if (net != cachedNet) { cachedNet = net; falls = net->waterfalls(); s0Held.clear(); oldDrawn.clear(); oldSprayed.clear(); oldRoared.clear(); nextPick = 0.0; }
    cachedRadius = pf->radius;
    const Vector3 cam = p->toLocal(world.camera.position);
    const float camR = Vector3Length(cam);
    if (camR < 1.0f) return;
    const double now = GetTime();
    if (now >= nextPick) {
        nextPick = now + 0.5;
        // Within the draw range of the camera (a chord on the sphere is close enough at these distances).
        const Vector3 camDir = Vector3Scale(cam, 1.0f / camR);
        const float cosMax = cosf((kFarRange + 200.0f) / pf->radius);
        std::vector<std::pair<float, int>> cand;
        for (int i = 0; i < (int)falls.size(); ++i) {
            if (Vector3DotProduct(falls[i].lip, camDir) < cosMax) continue;
            const float d = Vector3Distance(Vector3Scale(falls[i].lip, pf->radius + falls[i].top), cam);
            if (d < kFarRange) cand.push_back({ d, i });
        }
        std::sort(cand.begin(), cand.end());
        near.clear(); nearDist.clear();
        int nNear = 0;
        for (size_t k = 0; k < cand.size() && (int)near.size() < kMaxNear + kMaxFar; ++k) {
            if (cand[k].first < kStaticRange && nNear >= kMaxNear) continue; // (nearest first: the closest get the animated sheets)
            nNear += cand[k].first < kStaticRange;
            near.push_back(cand[k].second); nearDist.push_back(cand[k].first);
        }
    }
    // Mist rising from the pool and spray thrown off it, at the falls close by.
    if (now >= nextMist) {
        nextMist = now + 0.12;
        oldSprayed.clear();
        for (size_t k = 0; k < near.size(); ++k) {
            if (nearDist[k] > kMistRange + 60.0f) continue;
            const int i = near[k];
            if (S0HoldsFall(i, *p, *pf)) continue;
            const RiverNetwork::Fall& f = falls[i];
            const Frame fr = FrameOf(*pf, f);
            const DVec3 foot = SheetPoint(fr, 1.0f, 0.0f);
            const Vector3 footL = { (float)foot.x, (float)foot.y, (float)foot.z };
            if (Vector3Distance(footL, cam) > kMistRange) continue;
            EmitFootSpray(*p, fr, footL);
            oldSprayed.push_back(i);
        }
        for (const S0Fall& fall : s0Falls) {
            // the middle of the band's second row: the foot line's
            const size_t row = fall.band.size() / fallstrands::kBandAtM.size();
            const DVec3& mid = fall.band[row + row / 2];
            const Vector3 footL = { (float)mid.x, (float)mid.y, (float)mid.z };
            if (Vector3Distance(footL, cam) <= kMistRange) EmitFootSpray(*p, fall.fr, footL);
        }
    }
    // (#1242) The roar of the nearest falls (audio v2): at the pool, as loud as the fall is powerful, deeper the bigger.
    // (#6029) Of those S0 does not hold.
    oldRoared.clear();
    for (size_t k = 0; k < near.size() && (int)oldRoared.size() < kSounding; ++k)
        if (nearDist[k] < 220.0f && !S0HoldsFall(near[k], *p, *pf)) oldRoared.push_back(near[k]);
    if (Audio_V2()) {
        int* em = soundEm;
        static int snd = -2;
        if (snd == -2) snd = Audio_Sound("bed_waterfall");
        for (int k = 0; k < kSounding && snd >= 0; ++k) {
            const bool have = k < (int)oldRoared.size();
            if (!have) { if (em[k] >= 0) Audio_EmitterSetPlaying(em[k], false); continue; }
            const Frame fr = FrameOf(*pf, falls[oldRoared[k]]);
            const float power = PowerOf(fr);
            if (em[k] < 0) {
                AudioAttenuation att;
                att.refDistance = 4.0f + 0.5f * fr.width;
                att.maxDistance = 220.0f;
                att.lowpassDistance = 120.0f;
                em[k] = Audio_EmitterCreate(snd, AudioBus::Ambience, AudioPriority::Low, att, true);
                if (em[k] < 0) continue;
            }
            Audio_EmitterSetPosition(em[k], p->toWorldD(SheetPoint(fr, 0.9f, 0.0f)));
            Audio_EmitterSetVolume(em[k], 0.3f + 0.7f * power);
            Audio_EmitterSetPitch(em[k], 1.05f - 0.3f * power);
            Audio_EmitterSetPlaying(em[k], true);
        }
    }
}

void Waterfalls_Draw3D(Scene& world) {
    drawnLast = 0;
    s0surface::EndFrame(); // (#5985) after the water passes; here because it runs every drawn frame
    oldDrawn.clear();
    DrawS0Falls(world); // (#5756) its own switch; before the old sheet's early returns
    Planetoid* p = StartBody(world);
    const PlanetField* pf = p ? dynamic_cast<const PlanetField*>(p->field.get()) : nullptr;
    if (!pf || pf->rivers() != cachedNet) return;
    const DevRiver* dev = pf->devRiver(); // dev river patch: its falls' sheets, split by the lip's crest
    if (near.empty() && !dev) return;
    if (!BindFallShader(world)) return;
    rlDrawRenderBatchActive();
    rlDisableBackfaceCulling();
    rlDisableDepthMask(); // translucent: tested against the ground, writes no depth
    BeginShaderMode(shader.shader);
    auto toRender = [&](const DVec3& local) { return (p->toWorldD(local) - world.renderOrigin).toFloat(); };
    rlBegin(RL_TRIANGLES);
    const Vector3 camL = p->toLocal(world.camera.position);
    for (int i : near) {
        const RiverNetwork::Fall& f = falls[i];
        const Frame fr = FrameOf(*pf, f);
        const DVec3 mid = SheetPoint(fr, 0.5f, 0.0f);
        const float dist = Vector3Distance({ (float)mid.x, (float)mid.y, (float)mid.z }, camL);
        if (dist >= kFarRange || S0HoldsFall(i, *p, *pf)) continue;
        // (#2140) Out of view: the sheet (it spreads to 1.25 x its width and arcs out as it falls) and the foam disc at its foot.
        if (!world.inView(toRender(mid), (0.75f * fr.drop + 1.25f * fr.width + 2.0f) * p->scale)) continue;
        // Colour g: the sheet's opacity (fading in from kFarRange, #612); b: how animated it is (none beyond kStaticRange).
        const float fade = 1.0f - std::clamp((dist - 0.8f * kFarRange) / (0.2f * kFarRange), 0.0f, 1.0f);
        const float anim = 1.0f - std::clamp((dist - kNearRange) / (kStaticRange - kNearRange), 0.0f, 1.0f);
        const unsigned char g8 = (unsigned char)(255.0f * fade), b8 = (unsigned char)(255.0f * anim);
        const bool full = dist < kStaticRange;
        const int rows = full ? kRows : kFarRows, cols = full ? kCols : kFarCols;
        const Vector3 n = p->dirToWorld(fr.down); // the sheet faces downstream
        Vector3 grid[kRows + 1][kCols + 1];
        for (int r = 0; r <= rows; ++r)
            for (int c = 0; c <= cols; ++c) grid[r][c] = toRender(SheetPoint(fr, (float)r / rows, (float)c / cols - 0.5f));
        // The sheet: uv = (across 0..1, metres fallen), colour r = the fraction fallen, alpha 255 = sheet (the foam disc: 0).
        for (int r = 0; r < rows; ++r)
            for (int c = 0; c < cols; ++c) {
                const float u0 = (float)c / cols, u1 = (float)(c + 1) / cols;
                const float v0 = fr.drop * r / rows, v1 = fr.drop * (r + 1) / rows;
                const Vector3 q[4] = { grid[r][c], grid[r][c + 1], grid[r + 1][c + 1], grid[r + 1][c] };
                const float qu[4] = { u0, u1, u1, u0 }, qv[4] = { v0, v0, v1, v1 };
                const int tri[6] = { 0, 1, 2, 0, 2, 3 };
                for (int k : tri) {
                    rlColor4ub((unsigned char)(255.0f * qv[k] / std::max(fr.drop, 0.1f)), g8, b8, 255); // r: the fraction fallen
                    rlNormal3f(n.x, n.y, n.z);
                    rlTexCoord2f(qu[k], qv[k]);
                    rlVertex3f(q[k].x, q[k].y, q[k].z);
                }
            }
        ++drawnLast;
        oldDrawn.push_back(i);
        if (!full) continue;
        PutFoam(world, *p, fr, SheetPoint(fr, 1.0f, 0.0f), g8, b8);
    }
    if (dev)
        for (const DevRiver::Sheet& sh : dev->sheets) {
            const Vector3 c = { (float)sh.centre.x, (float)sh.centre.y, (float)sh.centre.z };
            if (Vector3Distance(c, camL) >= kFarRange || !world.inView(toRender(sh.centre), sh.size * p->scale)) continue;
            const Vector3 n = p->dirToWorld(sh.down);
            const float fallMax = std::max(0.1f, sh.verts.empty() ? 1.0f : sh.verts.back().fallen);
            for (const DevRiver::SheetVertex& v : sh.verts) {
                const Vector3 q = toRender(v.pos);
                rlColor4ub((unsigned char)(255.0f * v.share), (unsigned char)(255.0f * v.alpha), 255, 255);
                rlNormal3f(n.x, n.y, n.z);
                rlTexCoord2f(v.across, std::min(v.fallen, fallMax));
                rlVertex3f(q.x, q.y, q.z);
            }
            ++drawnLast;
        }
    rlEnd();
    EndShaderMode();
    rlEnableDepthMask();
    rlEnableBackfaceCulling();
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(S0Falls, ColumnFlowUsesTheFaceAxisComponent) {
    fallstrands::Sheet sh;
    sh.depth = { 0.5f, 1.0f };
    sh.velX = { -2.0f, 3.0f };
    sh.velY = { 4.0f, -5.0f };
    const S0ColumnFlow alongY0 = S0ColumnFlowOf(sh, true, 0); // West/East: flow along x, sign dropped
    EXPECT_FLOAT_EQ(alongY0.flow, 0.5f);
    EXPECT_FLOAT_EQ(alongY0.lipSpeed, 2.0f);
    const S0ColumnFlow alongX1 = S0ColumnFlowOf(sh, false, 1); // North/South: flow along y
    EXPECT_FLOAT_EQ(alongX1.flow, 1.0f);
    EXPECT_FLOAT_EQ(alongX1.lipSpeed, 5.0f);
    EXPECT_FLOAT_EQ(S0ColumnFlowOf(sh, true, 1).lipSpeed, 3.0f);
}
#endif
