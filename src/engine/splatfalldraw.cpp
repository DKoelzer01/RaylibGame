// (#6033) The splat falls on the GPU: emits points at the S0 spot's lips, moves them (splatfall.comp) and draws them as one
// water body (splatfall.vs/.fs into a half-size buffer, then splatfall_composite). One fall at a time: the lip faces of one
// direction near the biggest step by the camera. OpenGL 4.3 core only. See splatfall.h.
#include "splatfall.h"

#include "animclock.h"
#include "envflag.h"
#include "gpucompute.h"
#include "gpumem.h"
#include "gputimer.h"
#include "s0surface.h"
#include "s0terrain.h"
#include "scene.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"

#include "external/glad.h"
#include <raymath.h>
#include <rlgl.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

namespace {

using namespace splatfall;

constexpr int kPointBinding = 26, kRockBinding = 27;
constexpr int kAcross = 8;      // samples of the drawn lip per face
constexpr float kCellM = 0.25f; // the rock field's
constexpr float kGroupM = 24.0f, kAbsorb = 45.0f, kStretchS = 1.0f / 50.0f;

struct LipFace {
    int i = 0, j = 0, face = 0;
    float ox = 0, oy = 0, lipBed = 0, depth = 0, q = 0, landZ = 0;
    float height[kAcross] = {}; // the drawn lip
    float owed = 0;             // points not yet emitted
};

struct State {
    std::vector<LipFace> faces;
    uint64_t generation = 0;
    Field field;
    DVec3 centre{}; // box frame
    int cursor = 0, emitted = 0;
    double clock = -1;
    uint32_t rng = 0x6033;
    // GL
    bool ready = false, failed = false;
    ComputeProgram program;
    ComputeBuffer points, rock;
    HotShader splat{}, composite{};
    unsigned vao = 0, depthFbo = 0, depthTex = 0, fbo = 0, tex[2] = {};
    int width = 0, height = 0, depthFormat = 0;
} st;

float testQ = -1.0f;

float Random() {
    st.rng = st.rng * 1664525u + 1013904223u;
    return (st.rng >> 8) * (1.0f / 16777216.0f);
}

int Cap() { return Splatfall_Level() == 1 ? 6000 : 32000; }

// Where a face's line is along its outward direction, and the point at s (0..1) along it, `back` behind it.
void FacePoint(const LipFace& f, float cellM, float s, float back, float& x, float& y) {
    if (f.ox != 0) { x = (f.i + (f.ox > 0 ? 1 : 0)) * cellM - f.ox * back; y = (f.j + s) * cellM; }
    else { x = (f.i + s) * cellM; y = (f.j + (f.oy > 0 ? 1 : 0)) * cellM - f.oy * back; }
}
float FaceAlong(const LipFace& f, float cellM) { // dot(point on the face, out)
    float x, y;
    FacePoint(f, cellM, 0.5f, 0.0f, x, y);
    return x * f.ox + y * f.oy;
}

struct Ground {
    const s0surface::Source& src;
    const DensityField& field;
    const TerrainDeltas* edits;
    float Excess(float x, float y, float z) const {
        return field.density(s0surface::Local(src, x, y, z).toFloat(), edits) - ISO_LEVEL;
    }
    // The drawn ground's height at (x, y), searched down from z = from.
    float Height(float x, float y, float from) const {
        float z = from;
        while (z > from - 3.0f && Excess(x, y, z) < 0) z -= 0.05f;
        return z;
    }
};

// A drop belongs to the fall: it looks the same way as it and is beside one of its faces on the same step, or on the step
// above or below (its lip at another face's pool, or its pool at another face's lip).
bool Joins(const s0snap::Drop& d, const std::vector<LipFace>& faces, float cellM) {
    for (const LipFace& f : faces) {
        if (d.face != f.face) return false;
        const float away = std::hypot((float)(d.i - f.i), (float)(d.j - f.j)) * cellM;
        if (away <= 4.0f && std::fabs(d.lipBedM - f.lipBed) <= 1.5f) return true;
        if (away <= 8.0f && (std::fabs(d.lipBedM - f.landZ) <= 2.0f || std::fabs(d.landM - f.lipBed) <= 2.0f)) return true;
    }
    return false;
}

bool Has(const s0snap::Drop& d) {
    for (const LipFace& f : st.faces)
        if (d.i == f.i && d.j == f.j && d.face == f.face) return true;
    return false;
}

// True: S0 lists a face of the fall that is not gathered yet.
bool Grown(const s0snap::Snapshot& s) {
    for (const s0snap::Drop& d : s.drop)
        if (!Has(d) && Joins(d, st.faces, s.cellM)) return true;
    return false;
}

// The faces of the fall by the camera (every lip column of it, every step), added to those already there, and the rock
// field round them.
bool Gather(const s0surface::Source& src, const Ground& ground, Vector3 camL) {
    const s0snap::Snapshot& s = *src.snap;
    const auto add = [&](const s0snap::Drop& d) {
        LipFace f;
        f.i = d.i; f.j = d.j; f.face = d.face;
        f.ox = d.face == s0snap::kEast ? 1.0f : d.face == s0snap::kWest ? -1.0f : 0.0f;
        f.oy = d.face == s0snap::kNorth ? 1.0f : d.face == s0snap::kSouth ? -1.0f : 0.0f;
        f.lipBed = d.lipBedM; f.depth = d.lipDepthM; f.q = d.q; f.landZ = d.landM;
        for (int k = 0; k < kAcross; ++k) {
            float x, y;
            FacePoint(f, s.cellM, (k + 0.5f) / kAcross, 0.1f, x, y);
            f.height[k] = ground.Height(x, y, f.lipBed + 1.2f);
        }
        st.faces.push_back(f);
    };
    if (st.faces.empty()) {
        const s0snap::Drop* anchor = nullptr;
        float best = 0;
        for (const s0snap::Drop& d : s.drop) {
            const float away = Vector3Distance(
                s0surface::Local(src, (d.i + 0.5f) * s.cellM, (d.j + 0.5f) * s.cellM, d.lipBedM).toFloat(), camL);
            const float score = (d.lipBedM - d.landM) / (1.0f + away / 30.0f);
            if (away < 100.0f && score > best) { best = score; anchor = &d; }
        }
        if (!anchor) return false;
        add(*anchor);
    }
    for (bool more = true; more;) {
        more = false;
        for (const s0snap::Drop& d : s.drop)
            if (!Has(d) && Joins(d, st.faces, s.cellM)) { add(d); more = true; }
    }
    float lo[3] = { 1e9f, 1e9f, 1e9f }, hi[3] = { -1e9f, -1e9f, -1e9f };
    for (const LipFace& f : st.faces) {
        // the box round the face: behind the lip, the reach and a metre beyond, the foot to over the lip
        for (int k = 0; k < 2; ++k)
            for (float out : { -1.0f, kReachM + 1.0f }) {
                float px, py;
                FacePoint(f, s.cellM, (float)k, -out, px, py);
                lo[0] = std::min(lo[0], px); hi[0] = std::max(hi[0], px);
                lo[1] = std::min(lo[1], py); hi[1] = std::max(hi[1], py);
            }
        lo[2] = std::min(lo[2], f.landZ - 1.0f); hi[2] = std::max(hi[2], f.lipBed + 2.0f);
    }
    int n[3];
    for (int a = 0; a < 3; ++a) n[a] = std::clamp((int)std::ceil((hi[a] - lo[a]) / kCellM) + 3, 4, 128);
    const double start = GetTime();
    st.field = BuildField(lo[0] - kCellM, lo[1] - kCellM, lo[2] - kCellM, n[0], n[1], n[2], kCellM,
                          [&](float x, float y, float z) { return ground.Excess(x, y, z); });
    st.centre = DVec3(Vector3{ 0.5f * (lo[0] + hi[0]), 0.5f * (lo[1] + hi[1]), 0.5f * (lo[2] + hi[2]) });
    printf("splatfall: %d faces of %d drops, field %d x %d x %d in %.0f ms\n", (int)st.faces.size(), (int)s.drop.size(),
           n[0], n[1], n[2], (GetTime() - start) * 1e3);
    for (const LipFace& f : st.faces)
        printf("splatfall:   face %d,%d dir %d lip %.1f land %.1f q %.3f\n", f.i, f.j, f.face, f.lipBed, f.landZ, f.q);
    return true;
}

// A step's water runs on over the step below it: each face's points live down to the pool under the whole chain.
void Chain() {
    for (bool more = true; more;) {
        more = false;
        for (LipFace& f : st.faces)
            for (const LipFace& g : st.faces)
                if (g.landZ < f.landZ - 0.5f && std::fabs(g.lipBed - f.landZ) <= 2.0f) { f.landZ = g.landZ; more = true; }
    }
}

// The flows of this tick; a face S0 no longer lists sends nothing.
void Refresh(const s0snap::Snapshot& s) {
    for (LipFace& f : st.faces) {
        f.q = 0;
        for (const s0snap::Drop& d : s.drop)
            if (d.i == f.i && d.j == f.j && d.face == f.face) { f.q = d.q; f.depth = d.lipDepthM; f.landZ = d.landM; }
    }
    Chain();
}

bool Init() {
    if (st.failed) return false;
    if (st.ready) return true;
    st.splat.vsPath = "resources/splatfall.vs";
    st.splat.fsPath = "resources/splatfall.fs";
    st.composite.vsPath = "resources/splatfall_composite.vs";
    st.composite.fsPath = "resources/splatfall_composite.fs";
    bool ok = Compute_Available() && st.program.load("resources/compute/splatfall.comp");
    if (ok) {
        st.splat.reloadIfChanged(true);
        st.composite.reloadIfChanged(true);
        ok = st.splat.shader.id > 0 && st.composite.shader.id > 0;
    }
    if (!ok) {
        TraceLog(LOG_WARNING, "splatfall: unavailable, no splat falls");
        st.failed = true;
        return false;
    }
    GpuMemTag tag("splats");
    const std::vector<Point> dead(Cap());
    st.points.create((unsigned)(dead.size() * sizeof(Point)), dead.data());
    glGenVertexArrays(1, &st.vao);
    st.ready = true;
    return true;
}

void Emit(const s0surface::Source& src, float dt) {
    const float cellM = src.snap->cellM;
    float total = 0;
    for (const LipFace& f : st.faces) total += (testQ >= 0 ? testQ : f.q) * cellM;
    const float volume = PointVolume(total, Cap(), Splatfall_Level() == 1 ? 2e-4f : 5e-5f);
    std::vector<Point> fresh;
    for (LipFace& f : st.faces) {
        const float q = testQ >= 0 ? testQ : f.q;
        if (!(q > 0) || dt <= 0) continue;
        const float speed = LipSpeed(q), film = FilmM(q);
        float cum[kAcross];
        LipShares(f.height, kAcross, film, cum);
        for (f.owed += q * cellM / volume * dt; f.owed >= 1.0f && (int)fresh.size() < Cap() / 4; f.owed -= 1.0f) {
            const float u = AlongFace(cum, kAcross, Random());
            Point p;
            FacePoint(f, cellM, u, kBehindM - Random() * speed * dt, p.px, p.py);
            const float bed = f.height[std::min((int)(u * kAcross), kAcross - 1)];
            p.pz = bed + kSkinM + Random() * std::min(film, 1.0f);
            p.age = 0;
            const float v = speed * (0.9f + 0.2f * Random()), side = (Random() - 0.5f) * 0.15f * speed;
            p.vx = f.ox * v - f.oy * side;
            p.vy = f.oy * v + f.ox * side;
            p.filmM = film * (0.6f + 0.8f * Random()); // some of the water clings harder than the rest
            p.outX = f.ox; p.outY = f.oy;
            p.lipAlong = FaceAlong(f, cellM);
            p.landZ = f.landZ;
            p.lipSpeed = v;
            p.seed = Random();
            p.radius = PointRadius(volume) * (0.7f + 0.6f * p.seed);
            p.lipZ = bed + film;
            fresh.push_back(p);
        }
    }
    const int cap = Cap(), n = (int)fresh.size(), first = std::min(n, cap - st.cursor);
    if (first > 0) st.points.upload(fresh.data(), first * sizeof(Point), st.cursor * sizeof(Point));
    if (n > first) st.points.upload(fresh.data() + first, (n - first) * sizeof(Point), 0);
    st.cursor = (st.cursor + n) % cap;
    st.emitted += n;
}

void Targets(int width, int height, int depthFormat) {
    if (width == st.width && height == st.height && depthFormat == st.depthFormat) return;
    if (!st.fbo) { glGenFramebuffers(1, &st.fbo); glGenFramebuffers(1, &st.depthFbo); }
    if (st.depthTex) { glDeleteTextures(1, &st.depthTex); glDeleteTextures(2, st.tex); }
    st.width = width; st.height = height; st.depthFormat = depthFormat;
    const auto make = [](unsigned& id, int format, int w, int h, int filter) {
        glGenTextures(1, &id);
        glBindTexture(GL_TEXTURE_2D, id);
        glTexStorage2D(GL_TEXTURE_2D, 1, format, w, h);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, filter);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, filter);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
    };
    make(st.depthTex, depthFormat, width, height, GL_NEAREST);
    const bool stencil = depthFormat == GL_DEPTH24_STENCIL8 || depthFormat == GL_DEPTH32F_STENCIL8;
    glBindFramebuffer(GL_FRAMEBUFFER, st.depthFbo);
    glFramebufferTexture2D(GL_FRAMEBUFFER, stencil ? GL_DEPTH_STENCIL_ATTACHMENT : GL_DEPTH_ATTACHMENT, GL_TEXTURE_2D, st.depthTex, 0);
    glDrawBuffer(GL_NONE);
    glReadBuffer(GL_NONE);
    glBindFramebuffer(GL_FRAMEBUFFER, st.fbo);
    for (int k = 0; k < 2; ++k) {
        make(st.tex[k], GL_RGBA16F, std::max(width / 2, 1), std::max(height / 2, 1), GL_LINEAR);
        glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0 + k, GL_TEXTURE_2D, st.tex[k], 0);
    }
    const GLenum both[2] = { GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1 };
    glDrawBuffers(2, both);
    glBindTexture(GL_TEXTURE_2D, 0);
}

// The depth format of the framebuffer being drawn into, for a depth blit (which wants the same one).
int DepthFormat(int fbo) {
    const GLenum at = fbo ? GL_DEPTH_ATTACHMENT : GL_DEPTH;
    GLint bits = 0, type = 0, stencil = 0;
    glGetFramebufferAttachmentParameteriv(GL_DRAW_FRAMEBUFFER, at, GL_FRAMEBUFFER_ATTACHMENT_DEPTH_SIZE, &bits);
    glGetFramebufferAttachmentParameteriv(GL_DRAW_FRAMEBUFFER, at, GL_FRAMEBUFFER_ATTACHMENT_COMPONENT_TYPE, &type);
    GLint object = 0;
    glGetFramebufferAttachmentParameteriv(GL_DRAW_FRAMEBUFFER, fbo ? GL_STENCIL_ATTACHMENT : GL_STENCIL,
                                          GL_FRAMEBUFFER_ATTACHMENT_OBJECT_TYPE, &object);
    if (object != GL_NONE)
        glGetFramebufferAttachmentParameteriv(GL_DRAW_FRAMEBUFFER, fbo ? GL_STENCIL_ATTACHMENT : GL_STENCIL,
                                              GL_FRAMEBUFFER_ATTACHMENT_STENCIL_SIZE, &stencil);
    if (type == GL_FLOAT) return stencil ? GL_DEPTH32F_STENCIL8 : GL_DEPTH_COMPONENT32F;
    if (stencil) return GL_DEPTH24_STENCIL8;
    return bits == 16 ? GL_DEPTH_COMPONENT16 : GL_DEPTH_COMPONENT24;
}

void Render(Scene& world, const s0surface::Source& src, const Planetoid& body, float volume) {
    GLint target = 0, vp[4] = {}, vao = 0, depthFunc = GL_LESS;
    glGetIntegerv(GL_DRAW_FRAMEBUFFER_BINDING, &target);
    glGetIntegerv(GL_VIEWPORT, vp);
    glGetIntegerv(GL_VERTEX_ARRAY_BINDING, &vao);
    glGetIntegerv(GL_DEPTH_FUNC, &depthFunc);
    const GLboolean cull = glIsEnabled(GL_CULL_FACE), depthTest = glIsEnabled(GL_DEPTH_TEST), scissor = glIsEnabled(GL_SCISSOR_TEST);
    const int format = DepthFormat(target);
    Targets(vp[2], vp[3], format);

    glDisable(GL_SCISSOR_TEST);
    glBindFramebuffer(GL_READ_FRAMEBUFFER, target);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER, st.depthFbo);
    glBlitFramebuffer(vp[0], vp[1], vp[0] + vp[2], vp[1] + vp[3], 0, 0, vp[2], vp[3], GL_DEPTH_BUFFER_BIT, GL_NEAREST);

    glBindFramebuffer(GL_FRAMEBUFFER, st.fbo);
    glViewport(0, 0, std::max(vp[2] / 2, 1), std::max(vp[3] / 2, 1));
    const float zero[4] = {};
    glClearBufferfv(GL_COLOR, 0, zero);
    glClearBufferfv(GL_COLOR, 1, zero);
    glDisable(GL_CULL_FACE);
    glDisable(GL_DEPTH_TEST);
    glEnable(GL_BLEND);
    glBlendFunc(GL_ONE, GL_ONE);

    // box frame -> render space (column major)
    const Vector3 e = body.dirToWorld(src.east), n = body.dirToWorld(src.north), u = body.dirToWorld(src.up);
    const Vector3 at = (body.toWorldD(s0surface::Local(src, (float)st.centre.x, (float)st.centre.y, (float)st.centre.z)) -
                        world.renderOrigin).toFloat();
    const Vector3 c = st.centre.toFloat();
    const Vector3 t = Vector3Subtract(at, Vector3Add(Vector3Add(Vector3Scale(e, c.x), Vector3Scale(n, c.y)), Vector3Scale(u, c.z)));
    const float box[16] = { e.x, e.y, e.z, 0, n.x, n.y, n.z, 0, u.x, u.y, u.z, 0, t.x, t.y, t.z, 1 };
    const Matrix view = rlGetMatrixModelview(), proj = rlGetMatrixProjection();

    const unsigned splat = st.splat.shader.id;
    glUseProgram(splat);
    rlSetUniformMatrix(glGetUniformLocation(splat, "uView"), view);
    rlSetUniformMatrix(glGetUniformLocation(splat, "uProj"), proj);
    glUniformMatrix4fv(glGetUniformLocation(splat, "uBox"), 1, GL_FALSE, box);
    glUniform1f(glGetUniformLocation(splat, "uVolume"), volume);
    glUniform1f(glGetUniformLocation(splat, "uStretchS"), kStretchS);
    glUniform1f(glGetUniformLocation(splat, "uTime"), (float)std::fmod(GameClock(), 1000.0));
    glUniform1i(glGetUniformLocation(splat, "uSceneDepth"), 0);
    glUniform1i(glGetUniformLocation(splat, "uReverseZ"), depthFunc == GL_GREATER || depthFunc == GL_GEQUAL);
    glActiveTexture(GL_TEXTURE0);
    glBindTexture(GL_TEXTURE_2D, st.depthTex);
    st.points.bind(kPointBinding);
    glBindVertexArray(st.vao);
    glDrawArraysInstanced(GL_TRIANGLE_STRIP, 0, 4, Cap());

    glBindFramebuffer(GL_FRAMEBUFFER, target);
    glViewport(vp[0], vp[1], vp[2], vp[3]);
    glBlendFunc(GL_ONE, GL_ONE_MINUS_SRC_ALPHA);
    rlDisableDepthMask();
    const unsigned comp = st.composite.shader.id;
    glUseProgram(comp);
    const Vector3 sun = world.frameSun;
    const auto toView = [&](Vector3 d) {
        return Vector3{ view.m0 * d.x + view.m4 * d.y + view.m8 * d.z, view.m1 * d.x + view.m5 * d.y + view.m9 * d.z,
                        view.m2 * d.x + view.m6 * d.y + view.m10 * d.z };
    };
    const Vector3 sunV = toView(sun), upV = toView(u);
    glUniform3f(glGetUniformLocation(comp, "uSun"), sunV.x, sunV.y, sunV.z);
    glUniform3f(glGetUniformLocation(comp, "uUp"), upV.x, upV.y, upV.z);
    glUniform3f(glGetUniformLocation(comp, "uAmbient"), world.frameAmbient.x, world.frameAmbient.y, world.frameAmbient.z);
    glUniform2f(glGetUniformLocation(comp, "uTan"), 1.0f / proj.m0, 1.0f / proj.m5);
    glUniform1f(glGetUniformLocation(comp, "uAbsorb"), kAbsorb);
    glUniform1i(glGetUniformLocation(comp, "uThick"), 0);
    glUniform1i(glGetUniformLocation(comp, "uNormal"), 1);
    glActiveTexture(GL_TEXTURE1);
    glBindTexture(GL_TEXTURE_2D, st.tex[1]);
    glActiveTexture(GL_TEXTURE0);
    glBindTexture(GL_TEXTURE_2D, st.tex[0]);
    glDrawArrays(GL_TRIANGLES, 0, 3);

    glActiveTexture(GL_TEXTURE1);
    glBindTexture(GL_TEXTURE_2D, 0);
    glActiveTexture(GL_TEXTURE0);
    glBindTexture(GL_TEXTURE_2D, 0);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA); // as rlgl records it
    rlEnableDepthMask();
    if (depthTest) glEnable(GL_DEPTH_TEST);
    if (cull) glEnable(GL_CULL_FACE);
    if (scissor) glEnable(GL_SCISSOR_TEST);
    glBindVertexArray((GLuint)vao);
    glUseProgram(0);
}

} // namespace

int Splatfall_Level() {
    static const int level = [] {
        const char* e = getenv("RAYLIBGAME_FALL_SPLATS");
        if (!e) return 0;
        return !strcmp(e, "low") || !strcmp(e, "1") ? 1 : !strcmp(e, "high") || !strcmp(e, "2") ? 2 : 0;
    }();
    return level;
}

void Splatfall_SetQ(float q) { testQ = q; }

SplatfallStats Splatfall_Stats() {
    return { (int)st.faces.size(), st.emitted, (int)st.field.sd.size(), testQ };
}

void Splatfall_Draw(Scene& world) {
    if (!Splatfall_Level()) return;
    const s0surface::Source src = s0surface::SpotSource();
    Planetoid* body = world.objects.empty() ? nullptr : dynamic_cast<Planetoid*>(world.objects[0].get());
    if (!src.snap || !body || !body->field || !Init()) return;
    rlDrawRenderBatchActive();
    if (src.generation != st.generation) { st.generation = src.generation; st.faces.clear(); }
    if (st.faces.empty() || Grown(*src.snap)) {
        const Ground ground{ src, *body->field, body->edits.get() };
        const bool first = st.faces.empty();
        if (!Gather(src, ground, body->toLocal(world.camera.position))) return;
        st.rock.destroy();
        st.rock.create((unsigned)(st.field.sd.size() * sizeof(float)), st.field.sd.data(), false);
        if (first) st.clock = -1;
    }
    Refresh(*src.snap);

    const double now = GameClock();
    const float dt = st.clock < 0 ? 0.0f : (float)std::clamp(now - st.clock, 0.0, 0.1);
    st.clock = now;
    st.splat.reloadIfChanged();
    st.composite.reloadIfChanged();
    st.points.bind(kPointBinding);
    st.rock.bind(kRockBinding);
    if (dt > 0) {
        const int steps = std::max(1, (int)std::ceil(dt / kStepS - 0.01f));
        st.program.use();
        glUniform3i(st.program.uniform("uSize"), st.field.nx, st.field.ny, st.field.nz);
        st.program.setVec4("uGrid", st.field.x0, st.field.y0, st.field.z0, st.field.cellM);
        st.program.setFloat("uDt", dt / steps);
        st.program.setInt("uSteps", steps);
        st.program.dispatch((Cap() + 63) / 64);
        rlDisableShader();
        Emit(src, dt);
    }
    float total = 0;
    for (const LipFace& f : st.faces) total += (testQ >= 0 ? testQ : f.q) * src.snap->cellM;
    Render(world, src, *body, PointVolume(total, Cap(), Splatfall_Level() == 1 ? 2e-4f : 5e-5f));
    GpuTimer_Mark("splat:fall");
}

void Splatfall_Unload() {
    st.faces.clear();
    st.generation = 0;
    st.emitted = 0;
    if (!st.ready) return;
    GpuMemTag tag("splats");
    st.points.destroy();
    st.rock.destroy();
    glDeleteVertexArrays(1, &st.vao);
    if (st.fbo) {
        glDeleteFramebuffers(1, &st.fbo);
        glDeleteFramebuffers(1, &st.depthFbo);
        glDeleteTextures(1, &st.depthTex);
        glDeleteTextures(2, st.tex);
    }
    st.program.unload();
    st.splat.unload();
    st.composite.unload();
    st.vao = st.fbo = st.depthFbo = st.depthTex = 0;
    st.width = st.height = st.depthFormat = 0;
    st.ready = false;
}
