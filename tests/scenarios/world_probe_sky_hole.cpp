// tmp branch only: does the sky hole on a terrain edit show for single pickaxe strokes, and with S0 off?
// Capture with --record-on-cue: strokes every 30 frames from cue frame 30, then a big gap.
#include "scenario.h"
#include "jobsystem.h"
#include "s0spot.h"
#include "envflag.h"
#include "picturemetrics.h"
#include "s0terrain.h"
#include "voxel.h"
#include "weather.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

namespace {

constexpr int kHalf = 64;
constexpr float kWallX = 40.0f;
constexpr float kStrokeY = -7.0f;

struct State {
    s0terrain::Spot sp;
    float wy = 0.0f; // the wall's middle, m north
    int frame = 0, strokes = 0, idleWait = 0;
    bool busy = false, gapIdle = false;
    bool skyOn = false, haveSkyRef = false; // RAYLIBGAME_SKY_COUNT=1: count sky-coloured pixels after the gap
    int skyR = 0, skyG = 0, skyB = 0, skyFrames = 0;
    std::vector<std::vector<unsigned char>> skyMasks;
    int skyMaskW = 0, skyMaskH = 0;
    std::vector<EditFrameSample> samples; // (#6170) one per step invocation from cue onward
    bool haveSample = false; double lastSampleMs = 0.0;
    bool haveGapEdit = false; double gapEditMs = 0.0; // steady_clock ms when the big gap was applied
};

// (#6170) Record one frame sample on every invocation from cue onward: steady_clock ms
// and the delta since the previous sample (0 for the first sample).
void Sample(State& st) {
    const double now = World_ArrivalNowMs();
    st.samples.push_back(EditFrameSample{ now, st.haveSample ? now - st.lastSampleMs : 0.0 });
    st.lastSampleMs = now; st.haveSample = true;
}

float GroundM(const State& st, float x, float y) {
    const int i = std::clamp((int)std::floor(x) + kHalf, 0, s0terrain::kNx - 1);
    const int j = std::clamp((int)std::floor(y) + kHalf, 0, s0terrain::kNy - 1);
    return st.sp.floorM + (float)((double)st.sp.bedUm[(size_t)j * s0terrain::kNx + i] * 1e-6);
}

Vector3 Local(float R, float x, float y, float z) { return Vector3Scale(s0terrain::DirAt(x, y, R), R + z); }

void Hold(ScenarioCtx& c, const State& st) {
    const float R = c.field->radius;
    const float ex = 28.0f, ey = st.wy - 13.0f;
    const Vector3 eye = Local(R, ex, ey, GroundM(st, ex, ey) + 8.0f);
    const Vector3 look = Local(R, kWallX, st.wy - 3.0f, GroundM(st, kWallX, st.wy - 3.0f) + 0.5f);
    const Vector3 up = s0terrain::DirAt(ex, ey, R);
    gScenarioCamera = true;
    c.camera(eye, look, up);
    Vector3 back = Vector3Subtract(eye, look);
    back = Vector3Normalize(Vector3Subtract(back, Vector3Scale(up, Vector3DotProduct(back, up))));
    const Vector3 sun = Vector3Normalize(Vector3Add(Vector3Scale(up, sinf(50.0f * DEG2RAD)), Vector3Scale(back, cosf(50.0f * DEG2RAD))));
    c.world.sunDirection = c.body->dirToWorld(sun);
    Weather_Force((int)WeatherKind::Clear);
}

// One iron-pickaxe stroke on the placed wall (soil: radius 0.7, the sphere half a radius in along the view).
bool Stroke(ScenarioCtx& c, State& st) {
    static const float kH[] = { 0.2f, 0.9f, 1.6f, 0.5f, 1.2f };
    const float R = c.field->radius;
    const float y = st.wy + kStrokeY;
    const float g = GroundM(st, kWallX - 2.0f, y);
    for (int tries = 0; tries < 5; ++tries) {
        const Vector3 from = Local(R, kWallX - 8.0f, y, g + 1.6f);
        const Vector3 to = Local(R, kWallX + 2.5f, y, g + kH[(st.strokes + tries) % 5]);
        const Vector3 dir = Vector3Normalize(Vector3Subtract(to, from));
        for (float t = 0.0f; t < Vector3Distance(from, to) + 0.5f; t += 0.05f) {
            const Vector3 p = Vector3Add(from, Vector3Scale(dir, t));
            if (c.body->densityAt(p) < ISO_LEVEL) continue;
            TerrainEdit e{};
            e.radius = 0.7f;
            e.center = Vector3Add(p, Vector3Scale(dir, 0.35f));
            e.carve = true;
            ApplyTerrainEdits(*c.body, &e, 1, EditCause::Player);
            char s[160];
            snprintf(s, sizeof s, "stroke %d at clip frame %d, %.2f m along the view, aim height %.1f", st.strokes, st.frame, t, kH[(st.strokes + tries) % 5]);
            c.note(s);
            return true;
        }
    }
    c.note("stroke: nothing solid on the ray");
    return false;
}

void Probe(ScenarioDef& s, bool s0, float wy) {
    auto st = std::make_shared<State>();
    st->wy = wy;
    st->skyOn = EnvFlag("RAYLIBGAME_SKY_COUNT");
    s.tags = { "world" };
    s.world = ScenarioWorld::Planet;
    if (s0) s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_WATER_S0_SPOT", "1" }, { "RAYLIBGAME_FALLS_DRAW", "1" } };
    s.args = { "--no-hud", "--record-on-cue" };
    s.timeout = 900.0;
    s.record = false;
    s.needsRender = true;
    s.step("the spot", 200.0, [st](ScenarioCtx& c) {
        std::string why;
        if (!c.check("the spot builds", s0terrain::Build(*c.field, c.body->edits.get(), st->sp, &why), why)) {
            c.fail(why);
            return true;
        }
        Hold(c, *st);
        return true;
    });
    s.step("fill the wall", 200.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        c.waitingFor("an idle world");
        if (c.t < 3.0 || !WorldIdle()) return false;
        const float R = c.field->radius;
        std::vector<TerrainEdit> dam;
        const int w = (int)st->wy;
        for (int j = -16; j <= 16; j += 2)
            for (float up = 0.0f; up <= 4.0f; up += 2.0f) {
                TerrainEdit e{};
                e.center = Local(R, kWallX, (float)(w + j), GroundM(*st, kWallX, (float)(w + j)) + up);
                e.radius = 2.5f;
                e.fill = true;
                dam.push_back(e);
            }
        if (w == 0) { // banks behind the wall, as world/s0-user-dam has them
            const float crest = GroundM(*st, kWallX, 0.0f) + 5.0f;
            for (float x = kWallX; x <= 63.5f; x += 2.0f)
                for (float side : { -10.0f, 10.0f })
                    for (float alt = GroundM(*st, x, side); alt < crest - 0.5f; alt += 2.0f) {
                        TerrainEdit e{};
                        e.center = Local(R, x, side, std::min(alt, crest - 2.5f));
                        e.radius = 2.5f;
                        e.fill = true;
                        dam.push_back(e);
                    }
        }
        ApplyTerrainEdits(*c.body, dam.data(), dam.size());
        return true;
    });
    s.step("water rises, world idle, cue", 900.0, [st, s0](ScenarioCtx& c) {
        Hold(c, *st);
        c.waitingFor("an idle world");
        if (s0) {
            const s0spot::Spot* spot = s0spot::Active();
            if (!spot) return false;
            if (spot->snapshot().at(kHalf + (int)kWallX + 3, kHalf).depthM < 2.0f && c.t < 300.0) {
                for (int k = 0; k < 8; ++k) s0spot::Frame(c.world, 0.05);
                return false;
            }
        }
        if (c.t < 5.0 || !WorldIdle()) return false;
        c.cue();
        st->frame = 0;
        if (st->skyOn) { // sample the sky colour on screen before any edit (no fixed constant)
            Image shot = LoadImageFromScreen();
            if (shot.data && shot.format == PIXELFORMAT_UNCOMPRESSED_R8G8B8A8 && shot.width > 0 && shot.height > 0) {
                const unsigned char* p = (const unsigned char*)shot.data + ((size_t)(shot.height / 8) * shot.width + shot.width / 2) * 4;
                st->skyR = p[0]; st->skyG = p[1]; st->skyB = p[2]; st->haveSkyRef = true;
            }
            UnloadImage(shot);
        }
        return true;
    });
    s.step("strokes", 600.0, [st](ScenarioCtx& c) {
        Sample(*st);
        Hold(c, *st);
        const int f = st->frame++;
        if (st->busy && WorldIdle()) {
            char t[96];
            snprintf(t, sizeof t, "world idle again %d frames after the edit (clip frame %d)", st->idleWait, f);
            c.note(t);
            st->busy = false;
        }
        if (st->busy) ++st->idleWait;
        if (f >= 30 && f % 30 == 0 && st->strokes < 16) {
            if (Stroke(c, *st)) { st->busy = true; st->idleWait = 0; }
            ++st->strokes;
        }
        return f >= 510;
    });
    s.step("open a big gap", 10.0, [st](ScenarioCtx& c) {
        Sample(*st);
        Hold(c, *st);
        const float R = c.field->radius;
        std::vector<TerrainEdit> gap;
        for (int j = -4; j <= 4; ++j)
            for (float x = kWallX - 1.5f; x <= kWallX + 1.5f; x += 1.5f)
                for (float up = 3.0f; up <= 7.0f; up += 2.0f) {
                    TerrainEdit e{};
                    e.center = Local(R, x, st->wy + (float)j, GroundM(*st, kWallX, st->wy) + up);
                    e.radius = 3.0f;
                    e.carve = true;
                    gap.push_back(e);
                }
        ApplyTerrainEdits(*c.body, gap.data(), gap.size());
        st->gapEditMs = World_ArrivalNowMs(); st->haveGapEdit = true; // (#6170) window start for the after line
        World_WatchLastEdit(); // (#6170) arrival watch on the gap's requested nodes
        char t[64];
        snprintf(t, sizeof t, "big gap at clip frame %d", st->frame);
        c.note(t);
        return true;
    });
    s.step("sky count after the gap", 300.0, [st](ScenarioCtx& c) {
        Sample(*st);
        Hold(c, *st);
        if (!st->skyOn) return true; // RAYLIBGAME_SKY_COUNT unset: nothing to count
        if (st->haveSkyRef && st->skyFrames < 180) {
            Image shot = LoadImageFromScreen();
            if (shot.data && shot.format == PIXELFORMAT_UNCOMPRESSED_R8G8B8A8 && shot.width > 0 && shot.height > 0) {
                const int x0 = (int)(0.35f * shot.width), y0 = (int)(0.30f * shot.height);
                const int x1 = (int)(0.65f * shot.width), y1 = (int)(0.70f * shot.height);
                if (st->skyFrames == 0) { st->skyMaskW = x1 - x0; st->skyMaskH = y1 - y0; }
                if (st->skyMaskW == x1 - x0 && st->skyMaskH == y1 - y0 && st->skyMaskW > 0 && st->skyMaskH > 0) {
                    std::vector<unsigned char> mask((size_t)st->skyMaskW * (size_t)st->skyMaskH);
                    Picture_SkyMask((const unsigned char*)shot.data, shot.width, shot.height,
                                    x0, y0, x1, y1, st->skyR, st->skyG, st->skyB, 12, mask.data());
                    st->skyMasks.push_back(std::move(mask));
                    ++st->skyFrames;
                }
            }
            UnloadImage(shot);
        }
        if (st->skyFrames < 180) return false;
        // Last mask is settled; earlier masks count pixels sky now but not settled (transient hole).
        const std::vector<unsigned char>& settled = st->skyMasks.back();
        long maxK = 0, framesPositive = 0;
        for (size_t i = 0; i < st->skyMasks.size(); ++i) {
            const long k = st->skyMasks[i].size() == settled.size()
                ? Picture_SkyTransient(st->skyMasks[i].data(), settled.data(), st->skyMasks[i].size()) : 0;
            char t[96];
            snprintf(t, sizeof t, "sky-transient: frame=%d pixels=%ld", (int)i + 1, k);
            c.note(t);
            if (k > maxK) maxK = k;
            if (k > 0) ++framesPositive;
        }
        char t[96];
        snprintf(t, sizeof t, "sky-transient: max=%ld frames-positive=%ld", maxK, framesPositive);
        c.note(t);
        return true;
    });
    s.step("after the gap", 60.0, [st](ScenarioCtx& c) {
        Sample(*st);
        Hold(c, *st);
        const int f = ++st->frame;
        if (!st->gapIdle && WorldIdle()) {
            char t[64];
            snprintf(t, sizeof t, "world idle after the gap at clip frame %d", f);
            c.note(t);
            st->gapIdle = true;
        }
        return f >= 600 && (st->gapIdle || f >= 1200); // 1200: give up, the world never went idle
    });
    s.step("edit-frames probe", 45.0, [st](ScenarioCtx& c) {
        Sample(*st); // no screen reads in this step
        Hold(c, *st);
        if (!st->haveGapEdit) return true;
        const EditArrivalStats a = World_EditArrivalStats();
        const double now = World_ArrivalNowMs();
        if (!a.complete && now - st->gapEditMs < 40000.0) return false; // 40 s timeout for arrival
        const double endMs = a.complete ? a.lastMs + 1000.0 : now; // last arrival + 1000 ms, or now on timeout
        const EditFrameWindow after = EditFramesWindow(st->samples, st->gapEditMs, endMs);
        char t[192];
        if (a.complete) {
            snprintf(t, sizeof t, "edit-frames: window=after frames=%zu worst=%.1f over33=%zu wall_s=%.3f", after.frames, after.worstMs, after.over33, after.wallS);
            c.note(t);
            const double len = endMs - st->gapEditMs; // equal-length window ending at the edit
            const EditFrameWindow before = EditFramesWindow(st->samples, st->gapEditMs - len, st->gapEditMs);
            snprintf(t, sizeof t, "edit-frames: window=before frames=%zu worst=%.1f over33=%zu wall_s=%.3f", before.frames, before.worstMs, before.over33, before.wallS);
            c.note(t);
        } else {
            snprintf(t, sizeof t, "edit-frames: window=after frames=%zu worst=%.1f over33=%zu wall_s=%.3f timeout=1", after.frames, after.worstMs, after.over33, after.wallS);
            c.note(t); // no before line: the after window is [edit, now), not arrival-bounded
        }
        return true;
    });
    s.step("the end", 30.0, [](ScenarioCtx&) {
        gScenarioCamera = false;
        Weather_Force(-1);
        return true;
    });
}

} // namespace

SCENARIO("world/probe-hole-s0") { Probe(s, true, 0.0f); }
SCENARIO("world/probe-hole-old") { Probe(s, false, 0.0f); }
SCENARIO("world/probe-hole-dry") { Probe(s, false, 36.0f); }
