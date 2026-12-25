#include "scene.h"
#include "s0world.h"
#include "animclock.h"
#include "artdraw.h"
#include "biomevariants.h"
#include "envflag.h"
#include "fluid.h"
#include "wind.h"
#include "gpumem.h"
#include "headless.h"
#include "instancebatch.h"
#include "ores.h"
#include "particles.h"
#include "plots.h"
#include "terrainmaterial.h"
#include "gputimer.h"
#include "gpucompute.h"
#include "utils/logger.h"
#include "profiler.h"
#include "worldtypes.h"
#include "world.h"
#include "scenetarget.h"
#include "splatrender.h"
#include "skycube.h"
#include "skyhalf.h"
#include "skyphys.h"
#include "presetknobs.h"
#include "startphases.h"
#include "starmath.h"
#include "terraingpu.h"
#include "translucent.h"
#include "trees.h"
#include "uniformcache.h"
#include "external/glad.h"
#include <raylib.h>
#include <rlgl.h>
#include <cmath>
#include <algorithm>

static const int SHADOW_MAP_SIZE = PresetKnob_ShadowMapSize(); // (#4888) 2048 unless RAYLIBGAME_SHADOW_MAP

bool benchMode = false; // set by the game executables (--bench)

static int gShadowQuality = 2; // (#4881) 0 Low, 1 Medium, 2 High
void Scene_SetShadowQuality(int quality) { gShadowQuality = std::clamp(quality, 0, 2); }
int Scene_ShadowQuality() { return gShadowQuality; }
bool Scene_WideShadowsWanted(int quality) { return quality >= 1; }

static bool gShadowsMinimal = gSunShutFlags; // the environment's switch (voxel.h)
void Scene_SetShadowsMinimal(bool on) { gShadowsMinimal = on; if (on) SunShutFlags_Require(); }
bool Scene_ShadowsMinimal() { return gShadowsMinimal; }
static Scene* gSunScene = nullptr; // the scene being drawn
// The probe on one body. renderPos is render space: toLocalRenderD, not toLocal(renderPos + renderOrigin), which counted the
// origin twice and probed open sky beside the thing asked about.
static float SunShutOn(const Planetoid& body, Vector3 renderPos, const DVec3& renderOrigin) {
    Vector3 local = body.toLocalRenderD(renderPos, renderOrigin).toFloat();
    local = Vector3Add(local, Vector3Scale(Vector3Normalize(local), 1.25f)); // over a creature's feet or a machine
    float open = Particles_SkyAt(body, local) < 0.999f ? 0.0f : 1.0f; // terrain sky (cached): over 2 m under ground is shut
    if (body.plots) open = std::min(open, Plots_SkyOpen(*body.plots, local)); // built roofs
    return 1.0f - std::clamp(open, 0.0f, 1.0f);
}
float Scene_SunShutAt(Vector3 renderPos) {
    if (!gShadowsMinimal || !gSunScene) return 0.0f;
    const Planetoid* p = NearestPlanetoid(*gSunScene, renderPos);
    if (!p || (p->kind != BodyKind::Planet && p->kind != BodyKind::Moon)) return 0.0f;
    return SunShutOn(*p, renderPos, gSunScene->renderOrigin);
}

// ---------------------------------------------------------------------------------------------
// HotShader
// ---------------------------------------------------------------------------------------------

// A shader source with `#include "file"` lines replaced by that file (relative to the including
// file's folder; one level deep is all the shaders use, but nesting works). The included paths are
// collected so hot reload also watches them.
static std::string ExpandShaderIncludes(const std::string& path, std::vector<std::string>& includes, int depth = 0) {
    char* text = LoadFileText(path.c_str());
    if (!text) return std::string();
    std::string src(text), out;
    UnloadFileText(text);
    const std::string dir = path.substr(0, path.find_last_of("/\\") + 1);
    size_t pos = 0;
    while (pos < src.size()) {
        size_t eol = src.find('\n', pos);
        if (eol == std::string::npos) eol = src.size();
        const std::string line = src.substr(pos, eol - pos);
        const size_t inc = line.find("#include");
        const size_t q0 = line.find('"'), q1 = line.rfind('"');
        if (inc != std::string::npos && line.find_first_not_of(" \t") == inc && q0 != std::string::npos && q1 > q0 && depth < 4) {
            const std::string file = dir + line.substr(q0 + 1, q1 - q0 - 1);
            includes.push_back(file);
            out += ExpandShaderIncludes(file, includes, depth + 1);
            out += "\n";
        } else {
            out += line;
            out += "\n";
        }
        pos = eol + 1;
    }
    return out;
}

// (#1769) A raylib Shader around an already linked program (a cached binary): the locations LoadShaderFromMemory sets, the
// same way (raylib 5.5 rcore.c, its names from config.h, which raylib keeps to itself). The default attributes were bound before
// the original link and the binary keeps them.
static Shader ShaderFromProgram(unsigned id) {
    Shader s{};
    if (id == 0) return s;
    s.id = id;
    s.locs = (int*)RL_CALLOC(RL_MAX_SHADER_LOCATIONS, sizeof(int)); // UnloadShader frees it with RL_FREE
    for (int i = 0; i < RL_MAX_SHADER_LOCATIONS; i++) s.locs[i] = -1;
    s.locs[SHADER_LOC_VERTEX_POSITION] = rlGetLocationAttrib(id, "vertexPosition");
    s.locs[SHADER_LOC_VERTEX_TEXCOORD01] = rlGetLocationAttrib(id, "vertexTexCoord");
    s.locs[SHADER_LOC_VERTEX_TEXCOORD02] = rlGetLocationAttrib(id, "vertexTexCoord2");
    s.locs[SHADER_LOC_VERTEX_NORMAL] = rlGetLocationAttrib(id, "vertexNormal");
    s.locs[SHADER_LOC_VERTEX_TANGENT] = rlGetLocationAttrib(id, "vertexTangent");
    s.locs[SHADER_LOC_VERTEX_COLOR] = rlGetLocationAttrib(id, "vertexColor");
    s.locs[SHADER_LOC_VERTEX_BONEIDS] = rlGetLocationAttrib(id, "vertexBoneIds");
    s.locs[SHADER_LOC_VERTEX_BONEWEIGHTS] = rlGetLocationAttrib(id, "vertexBoneWeights");
    s.locs[SHADER_LOC_MATRIX_MVP] = rlGetLocationUniform(id, "mvp");
    s.locs[SHADER_LOC_MATRIX_VIEW] = rlGetLocationUniform(id, "matView");
    s.locs[SHADER_LOC_MATRIX_PROJECTION] = rlGetLocationUniform(id, "matProjection");
    s.locs[SHADER_LOC_MATRIX_MODEL] = rlGetLocationUniform(id, "matModel");
    s.locs[SHADER_LOC_MATRIX_NORMAL] = rlGetLocationUniform(id, "matNormal");
    s.locs[SHADER_LOC_BONE_MATRICES] = rlGetLocationUniform(id, "boneMatrices");
    s.locs[SHADER_LOC_COLOR_DIFFUSE] = rlGetLocationUniform(id, "colDiffuse");
    s.locs[SHADER_LOC_MAP_DIFFUSE] = rlGetLocationUniform(id, "texture0");
    s.locs[SHADER_LOC_MAP_SPECULAR] = rlGetLocationUniform(id, "texture1");
    s.locs[SHADER_LOC_MAP_NORMAL] = rlGetLocationUniform(id, "texture2");
    return s;
}

// (#939) Bumped on every successful hot reload: GL may hand a new program the id of an unloaded one, so caches keyed by
// program id (WaterLocsFor) also compare this.
static unsigned g_hotShaderGen = 0;

bool HotShader::reloadIfChanged(bool force) {
    // Two file stats per shader cost ~20 us each on Windows: 20 a frame was ~0.35 ms of the main
    // thread. Look at most twice a second (each shader keeps its own clock).
    const double now = GetTime();
    if (!force && now - lastCheck < 0.5) return false;
    lastCheck = now;
    const long vt = GetFileModTime(vsPath.c_str());
    long ft = GetFileModTime(fsPath.c_str());
    for (const std::string& inc : includes) ft = std::max(ft, GetFileModTime(inc.c_str())); // included files count as the fs
    if (!force && vt == vsTime && ft == fsTime) return false;
    vsTime = vt;
    fsTime = ft;

    std::vector<std::string> incs;
    const std::string vsSrc = ExpandShaderIncludes(vsPath, incs), fsSrc = ExpandShaderIncludes(fsPath, incs);
    includes = incs;
    for (const std::string& inc : includes) fsTime = std::max(fsTime, GetFileModTime(inc.c_str()));
    // (#1769) The linked program from an earlier run when there is one (raylib's default vertex shader, used when vsSrc is
    // empty, is part of the program: its version is in the key).
    const std::string cacheFile = ProgramCache_Usable() ? ProgramCache_Path(fsPath, std::string(RAYLIB_VERSION) + "\n" + vsSrc + "\n// fragment\n" + fsSrc) : std::string();
    Shader s{};
    const double tc = GetTime();
    if (!cacheFile.empty()) s = ShaderFromProgram(ProgramCache_Load(cacheFile));
    if (s.id != 0) {
        LOG_DEBUG("Shader", "%s: cached binary in %.1f ms", fsPath.c_str(), (GetTime() - tc) * 1000.0); // (#2245)
        StartPhases::Accum("shaders-raster-warm", (GetTime() - tc) * 1000.0, "programs from the cache"); // (#2433)
    }
    if (s.id == 0) {
        const double t0 = GetTime();
        LOG_DEBUG("Shader", "%s: compiling (vs %s)", fsPath.c_str(), vsPath.empty() ? "raylib default" : vsPath.c_str()); // (#2245) a hang shows which
        s = LoadShaderFromMemory(vsSrc.empty() ? nullptr : vsSrc.c_str(), fsSrc.empty() ? nullptr : fsSrc.c_str());
        const double ms = (GetTime() - t0) * 1000.0;
        StartPhases::Accum("shaders-raster-cold", ms, "raster compiles"); // (#2433)
        if (IsShaderValid(s) && s.id != rlGetShaderIdDefault()) {
            LOG_DEBUG("Shader", "%s: compiled and linked in %.1f ms", fsPath.c_str(), ms);
            // a slow compile stalls its frame and every scenario's start (a cold driver cache)
            if (ms > 50.0) TraceLog(LOG_WARNING, "Shader %s: compiled and linked in %.0f ms", fsPath.c_str(), ms);
            if (!cacheFile.empty()) ProgramCache_Save(cacheFile, s.id);
        }
    }
    // On a compile/link error raylib hands back its default shader instead.
    if (!IsShaderValid(s) || s.id == rlGetShaderIdDefault()) {
        LOG_ERROR("Shader", "Shader %s / %s failed to compile; keeping previous version\n", vsPath.c_str(), fsPath.c_str());
        TraceLog(LOG_WARNING, "Shader %s failed to compile; keeping previous version", fsPath.c_str());
        return false;
    }
    unload();
    shader = s;
    ++g_hotShaderGen;
    TraceLog(LOG_WARNING, "Shader loaded: %s (id %u)", fsPath.c_str(), shader.id);
    return true;
}

void HotShader::unload() {
    if (shader.id > 0 && shader.id != rlGetShaderIdDefault()) UnloadShader(shader);
    shader = Shader{};
}

// ---------------------------------------------------------------------------------------------
// Shadow map: depth-texture-only framebuffer (same approach as raylib's shaders_shadowmap example).
// A real depth texture gives 24-bit precision instead of the 8 bits a colour channel would.
// ---------------------------------------------------------------------------------------------

// Depth-only clear between the far and near passes (rlgl only clears colour and depth together).
extern "C" { typedef void (*PfnClear)(unsigned int); extern PfnClear glad_glClear; }
static void ClearDepthBuffer() {
    rlDrawRenderBatchActive();
    if (glad_glClear) glad_glClear(0x00000100); // GL_DEPTH_BUFFER_BIT
}

// Translucent water: overlapping LOD copies of the sea must blend only once per pixel, so the
// stencil lets the first (nearest, see Planetoid::drawTransparent) water fragment claim it.
extern "C" {
    typedef void (*PfnEnable)(unsigned int);
    typedef void (*PfnStencilFunc)(unsigned int, int, unsigned int);
    typedef void (*PfnStencilOp)(unsigned int, unsigned int, unsigned int);
    extern PfnEnable glad_glEnable;
    extern PfnEnable glad_glDisable;
    typedef void (*PfnFlush)();
    extern PfnFlush glad_glFlush;
    extern PfnStencilFunc glad_glStencilFunc;
    extern PfnStencilOp glad_glStencilOp;
    typedef void (*PfnGetIntegerv)(unsigned int, int*);
    extern PfnGetIntegerv glad_glGetIntegerv;
    typedef void (*PfnDepthFunc)(unsigned int);
    extern PfnDepthFunc glad_glDepthFunc;
    typedef void (*PfnDepthRange)(double, double);
    extern PfnDepthRange glad_glDepthRange; // (#4884) the late sky dome
}
// Hand the queued commands to the GPU now (pass boundaries): without this the driver held the whole frame
// until the swap, so the GPU only started once the CPU had finished submitting, and CPU and GPU ran one
// after the other each frame instead of overlapping.
void KickGpu() { rlDrawRenderBatchActive(); if (glad_glFlush) glad_glFlush(); }

// MSAA sample count of the 3D pass (the scene target is made with the window's), read once: a glGet each frame
// can stall the driver (#204, #267).
// #745: distant forests read better (far trees grow, crowns and the canopy tint deepen). On by default (user, 2026-11-19, stronger); RAYLIBGAME_FAR_FOREST=0: off.
static float FarForestOn() {
    static const float on = [] { const char* e = getenv("RAYLIBGAME_FAR_FOREST"); return e && e[0] == '0' ? 0.0f : 1.0f; }();
    return on;
}
// #1979: per-tree height, width, lean and leaf hue (trees.vs / trees.fs). On by default; RAYLIBGAME_TREE_VARIATION=0: off (A/B).
static float TreeVariationOff() {
    static const float off = [] { const char* e = getenv("RAYLIBGAME_TREE_VARIATION"); return e && e[0] && !EnvFlag("RAYLIBGAME_TREE_VARIATION") ? 1.0f : 0.0f; }();
    return off;
}

static int SceneSamples() {
    static int samples = -1;
    if (samples < 0) { samples = 0; if (glad_glGetIntegerv) glad_glGetIntegerv(0x80A9, &samples); } // GL_SAMPLES
    return samples;
}

static void BeginWaterStencil() {
    rlDrawRenderBatchActive();
    if (!glad_glStencilFunc || !glad_glStencilOp) return;
    glad_glClear(0x00000400);                   // GL_STENCIL_BUFFER_BIT
    glad_glEnable(0x0B90);                      // GL_STENCIL_TEST
    glad_glStencilFunc(0x0202, 0, 0xFF);        // GL_EQUAL 0: unclaimed pixels only
    glad_glStencilOp(0x1E00, 0x1E00, 0x1E02);   // keep, keep, GL_INCR where drawn
}
static void EndWaterStencil() {
    rlDrawRenderBatchActive();
    if (glad_glDisable) glad_glDisable(0x0B90);
}

Vector3 Scene_SunColour(float k, Vector3 tint) {
    return { k * tint.x / 255.0f, k * tint.y / 255.0f, std::min(255.0f, (k + 6.0f) * tint.z) / 255.0f };
}

void SetShadowCompare(unsigned int depthTexture, bool on);
static RenderTexture2D LoadShadowmapRenderTexture(int width, int height) {
    RenderTexture2D target = { 0 };
    target.id = rlLoadFramebuffer();
    target.texture.width = width;
    target.texture.height = height;
    if (target.id > 0) {
        rlEnableFramebuffer(target.id);
        GpuMemTag gm149_("shadow maps"); // VRAM accounting (#302)
        target.depth.id = rlLoadTextureDepth(width, height, false);
        target.depth.width = width;
        target.depth.height = height;
        target.depth.format = 19; // DEPTH_COMPONENT_24BIT
        target.depth.mipmaps = 1;
        rlFramebufferAttach(target.id, target.depth.id, RL_ATTACHMENT_DEPTH, RL_ATTACHMENT_TEXTURE2D, 0);
        if (!rlFramebufferComplete(target.id)) TraceLog(LOG_WARNING, "Shadow map FBO incomplete");
        rlDisableFramebuffer();
        SetShadowCompare(target.depth.id, true);
    }
    return target;
}

// Hardware shadow comparison (sampler2DShadow in shadow.glsl): with a linear filter one lookup returns
// the bilinear-filtered result of comparing the four nearest texels. Off for the debug previews,
// which read the raw depth.
extern "C" {
    typedef void (*PfnBindTex)(unsigned int, unsigned int);
    typedef void (*PfnTexParami)(unsigned int, unsigned int, int);
    extern PfnBindTex glad_glBindTexture;
    extern PfnTexParami glad_glTexParameteri;
}
void SetShadowCompare(unsigned int depthTexture, bool on) {
    if (!glad_glBindTexture || !glad_glTexParameteri || depthTexture == 0) return;
    constexpr unsigned int TEX2D = 0x0DE1, MIN_FILTER = 0x2801, MAG_FILTER = 0x2800, LINEAR = 0x2601, NEAREST = 0x2600;
    constexpr unsigned int COMPARE_MODE = 0x884C, COMPARE_FUNC = 0x884D, COMPARE_REF = 0x884E, LEQUAL = 0x0203, WRAP_S = 0x2802, WRAP_T = 0x2803, CLAMP_EDGE = 0x812F;
    rlDrawRenderBatchActive();
    glad_glBindTexture(TEX2D, depthTexture);
    glad_glTexParameteri(TEX2D, COMPARE_MODE, on ? (int)COMPARE_REF : 0);
    glad_glTexParameteri(TEX2D, COMPARE_FUNC, (int)LEQUAL);
    glad_glTexParameteri(TEX2D, MIN_FILTER, (int)(on ? LINEAR : NEAREST));
    glad_glTexParameteri(TEX2D, MAG_FILTER, (int)(on ? LINEAR : NEAREST));
    glad_glTexParameteri(TEX2D, WRAP_S, (int)CLAMP_EDGE);
    glad_glTexParameteri(TEX2D, WRAP_T, (int)CLAMP_EDGE);
    glad_glBindTexture(TEX2D, 0);
}

static void UnloadShadowmapRenderTexture(RenderTexture2D target) {
    if (target.id > 0) rlUnloadFramebuffer(target.id); // also deletes attached depth texture
}

// ---------------------------------------------------------------------------------------------
// Scene
// ---------------------------------------------------------------------------------------------

// (#1603) The star cubemap (skybox.png, 32 MB on the GPU), shared: the menu's scene and the world's each loaded their own.
namespace {
    Texture2D gSkyCube{};
    int gSkyRefs = 0;
    Texture2D SkyCubemap_Acquire() {
        if (gSkyRefs++ == 0) {
            GpuMemTag gm_("sky"); // VRAM accounting (#302)
            Image img = LoadImage("resources/skybox.png");
            Image strip = CubeStripFromCross(img); // (#5307) not raylib's cross path: it uploads past its buffer
            gSkyCube = LoadTextureCubemap(strip, CUBEMAP_LAYOUT_LINE_VERTICAL);
            UnloadImage(strip);
            UnloadImage(img);
        }
        return gSkyCube;
    }
    void SkyCubemap_Release() { if (gSkyRefs > 0 && --gSkyRefs == 0) { UnloadTexture(gSkyCube); gSkyCube = Texture2D{}; } }
}

Scene::Scene(std::string name, bool isActive)
    : name(name), isActive(isActive),
      rootObject("root", "root", {0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 0.0f}, WHITE, 1.0f)
{
    // Skybox
    Mesh cube = GenMeshCube(1.0f, 1.0f, 1.0f);
    skybox = LoadModelFromMesh(cube);
    {
        const StartPhases::Timed timed("shaders-raster-cold", "raster compiles"); // (#2433)
        skybox.materials[0].shader = LoadShader("resources/skybox.vs", "resources/skybox.fs");
    }
    Shader& sky = skybox.materials[0].shader;
    const int kCubemapMap = MATERIAL_MAP_CUBEMAP, kZero = 0; // (not (int[1]){..}: g++ 12 on Linux rejects the address of a temporary array, #792)
    SetShaderValue(sky, GetShaderLocation(sky, "environmentMap"), &kCubemapMap, SHADER_UNIFORM_INT);
    SetShaderValue(sky, GetShaderLocation(sky, "doGamma"), &kZero, SHADER_UNIFORM_INT);
    SetShaderValue(sky, GetShaderLocation(sky, "vflipped"), &kZero, SHADER_UNIFORM_INT);
    skybox.materials[0].maps[MATERIAL_MAP_CUBEMAP].texture = SkyCubemap_Acquire(); // (#1603) one for both scenes (menu, world)

    // Materials. LoadMaterialDefault allocates the maps array once; we own it for the scene's lifetime.
    terrainMaterial = LoadMaterialDefault();
    depthMaterial = LoadMaterialDefault();
    waterMaterial = LoadMaterialDefault();
    water.reloadIfChanged(true);
    if (Fluid::SurfaceDrawOn()) waterSurface.reloadIfChanged(true);
    grass.reloadIfChanged(true);
    trees.reloadIfChanged(true);
    treeDepth.reloadIfChanged(true);
    farSphere.reloadIfChanged(true);
    parts.reloadIfChanged(true);
    atmosphereShader.reloadIfChanged(true);
    if (SkyHalf_On()) skyHalfShader.reloadIfChanged(true);
    atmosphereDome = LoadModelFromMesh(GenMeshCube(1.0f, 1.0f, 1.0f));

    shadowMap = LoadShadowmapRenderTexture(SHADOW_MAP_SIZE, SHADOW_MAP_SIZE);
    shadowNear = LoadShadowmapRenderTexture(SHADOW_MAP_SIZE, SHADOW_MAP_SIZE);
    farSpread = EnvFlag("RAYLIBGAME_FAR_SHADOW_SPREAD"); // its two maps are made by the first shadow pass that wants them
    wideShadows = EnvFlagOr("RAYLIBGAME_WIDE_SHADOWS", true); // #3042: "0", "false" or "off" also turn it off
    if (const char* e = getenv("RAYLIBGAME_WIDE_EVERY")) wideEvery = std::max(1, atoi(e)); // (#1163) A/B: 4 was the old cadence
    if (wideShadows) { shadowWide = LoadShadowmapRenderTexture(SHADOW_MAP_SIZE, SHADOW_MAP_SIZE); terrainMaterial.maps[MATERIAL_MAP_EMISSION].texture = shadowWide.depth; } // #138
    terrainMaterial.maps[MATERIAL_MAP_HEIGHT].texture = shadowNear.depth; // a spare slot: the near cascade
    terrainMaterial.maps[MATERIAL_MAP_BRDF].texture = shadowMap.depth;

    depth.reloadIfChanged(true);
    // First-load failure leaves depth.shader default (id 0, locs null): do not install it, or
    // ChunkBatch would read null locs. reloadIfChanged keeps the previous program on a failed
    // reload, so a failed reload never reaches here with an empty shader. (#6178)
    if (depth.shader.id != 0) depthMaterial.shader = depth.shader;
    else LOG_ERROR("Shader", "Shader %s failed on first load; depth material left with no shader\n", depth.fsPath.c_str());
    lighting.reloadIfChanged(true);
    if (lighting.shader.id == 0) LOG_ERROR("Shader", "Shader %s failed on first load; lighting locations not applied\n", lighting.fsPath.c_str());

    // Slot 0 is the sun. (Not rlights' CreateLight: it numbers lights with a global counter across
    // all scenes, so the second scene's sun was written into lights[1] and left there as a frozen
    // phantom light while slot 0 was the one being updated.)
    Light sun{};
    sun.type = LIGHT_DIRECTIONAL;
    sun.enabled = true;
    sun.position = Vector3Scale(sunDirection, sunDistance);
    sun.target = Vector3Zero();
    sun.color = WHITE;
    lights.push_back(sun);
    applyLightingShader();

    std::cout << "Scene created: " << name << std::endl;
}

void Scene::applyLightingShader() {
    Shader& s = lighting.shader;
    // First-load failure leaves a default Shader (id 0, locs null): writing s.locs[...] would
    // segfault. A failed reload keeps the previous program, so this only fires on first load. (#6178)
    if (s.id == 0 || s.locs == nullptr) return;
    // Map raylib's material slots to our sampler names. DrawMesh binds maps[i] to texture unit i
    // and sets locs[SHADER_LOC_MAP_DIFFUSE + i] = i, so textures can never end up on the wrong unit.
    s.locs[SHADER_LOC_MAP_ALBEDO]    = GetShaderLocation(s, "colorTexture");
    s.locs[SHADER_LOC_MAP_NORMAL]    = GetShaderLocation(s, "normalTexture");
    s.locs[SHADER_LOC_MAP_ROUGHNESS] = GetShaderLocation(s, "roughAoTexture");
    s.locs[SHADER_LOC_MAP_BRDF]      = GetShaderLocation(s, "shadowMap");
    s.locs[SHADER_LOC_MAP_HEIGHT]    = GetShaderLocation(s, "shadowMapNear");
    s.locs[SHADER_LOC_MAP_EMISSION]  = GetShaderLocation(s, "shadowMapWide"); // #138
    locViewPos    = GetShaderLocation(s, "viewPos");
    locLightSpace = GetShaderLocation(s, "lightSpaceMatrix");
    locAmbient    = GetShaderLocation(s, "ambient");
    locShadowRes  = GetShaderLocation(s, "shadowMapResolution");
    locTexScale   = GetShaderLocation(s, "texScale");
    locPalette    = GetShaderLocation(s, "palette");
    locFogColor   = GetShaderLocation(s, "fogColor");
    locFogDensity = GetShaderLocation(s, "fogDensity");
    locFogShell = GetShaderLocation(s, "fogShell");
    locChunkOrigin = GetShaderLocation(s, "chunkTexOrigin");
    locChunkClip = GetShaderLocation(s, "chunkClipMax");
    locTerrainLayers = GetShaderLocation(s, "terrainLayers");
    locSunOccluder = GetShaderLocation(s, "sunOccluder");
    // Always on its own unit: two samplers of different types (sampler2D / sampler2DArray) on one unit
    // make draws fail, and an unset sampler would default to unit 0, the albedo map's.
    { const int unit = ChunkBatch::kLayersUnit; if (locTerrainLayers >= 0) SetShaderValue(s, locTerrainLayers, &unit, SHADER_UNIFORM_INT); }
    { const int unit = kTerrainDetailUnit; const int loc = GetShaderLocation(s, "terrainDetail"); if (loc >= 0) SetShaderValue(s, loc, &unit, SHADER_UNIFORM_INT); }
    const Vector3 noClip = { 1e30f, 1e30f, 1e30f }; // default for anything that is not a chunk
    SetShaderValue(s, locChunkClip, &noClip, SHADER_UNIFORM_VEC3);
    { // (#1466) the ore table: each kind's mineral colour and pattern (ores.txt)
        float colours[3 * kOresMax]; int patterns[kOresMax];
        Ores_ShaderTable(colours, patterns);
        const int count = Ores_Count();
        if (const int loc = GetShaderLocation(s, "oreColour"); loc >= 0) SetShaderValueV(s, loc, colours, SHADER_UNIFORM_VEC3, kOresMax);
        if (const int loc = GetShaderLocation(s, "orePattern"); loc >= 0) SetShaderValueV(s, loc, patterns, SHADER_UNIFORM_INT, kOresMax);
        if (const int loc = GetShaderLocation(s, "oreCount"); loc >= 0) SetShaderValue(s, loc, &count, SHADER_UNIFORM_INT);
    }
    { // (#2785) the terrain materials' looks (terrain_materials.txt `look` rows)
        float surface[4 * kTerrainMaterialsMax] = {}, mul[3 * kTerrainMaterialsMax] = {}, over[4 * kTerrainMaterialsMax] = {}, glow[4 * kTerrainMaterialsMax] = {};
        const int count = TerrainMaterial_ShaderTable(surface, mul, over, glow);
        if (const int loc = GetShaderLocation(s, "matSurface"); loc >= 0) SetShaderValueV(s, loc, surface, SHADER_UNIFORM_VEC4, kTerrainMaterialsMax);
        if (const int loc = GetShaderLocation(s, "matMul"); loc >= 0) SetShaderValueV(s, loc, mul, SHADER_UNIFORM_VEC3, kTerrainMaterialsMax);
        if (const int loc = GetShaderLocation(s, "matOver"); loc >= 0) SetShaderValueV(s, loc, over, SHADER_UNIFORM_VEC4, kTerrainMaterialsMax);
        if (const int loc = GetShaderLocation(s, "matGlow"); loc >= 0) SetShaderValueV(s, loc, glow, SHADER_UNIFORM_VEC4, kTerrainMaterialsMax);
        if (const int loc = GetShaderLocation(s, "matCount"); loc >= 0) SetShaderValue(s, loc, &count, SHADER_UNIFORM_INT);
    }

    const int res = SHADOW_MAP_SIZE;
    SetShaderValue(s, locShadowRes, &res, SHADER_UNIFORM_INT);

    terrainMaterial.shader = s;
}

void Scene::reloadShaders() {
    if (lighting.reloadIfChanged(true)) applyLightingShader();
    if (depth.reloadIfChanged(true)) depthMaterial.shader = depth.shader;
}

// Mipmapped, trilinear + anisotropic. Without mipmaps a 2K texture minified onto distant terrain
// samples scattered texels: it shimmers and thrashes the texture cache.
static Texture2D UploadFiltered(Image& img) {
    GpuMemTag gm290_("terrain textures"); // VRAM accounting (#302)
    Texture2D t = LoadTextureFromImage(img);
    GenTextureMipmaps(&t);
    SetTextureFilter(t, TEXTURE_FILTER_TRILINEAR);
    SetTextureFilter(t, TEXTURE_FILTER_ANISOTROPIC_8X);
    SetTextureWrap(t, TEXTURE_WRAP_REPEAT);
    return t;
}

void Scene::loadTerrainTextures() {
    if (terrainTexturesLoaded) return;

    Image color = LoadImage("assets/textures/ground_0010_color_2k.jpg");
    ImageFormat(&color, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
    terrainMaterial.maps[MATERIAL_MAP_ALBEDO].texture = UploadFiltered(color);
    UnloadImage(color);

    // The source normal map is 16-bit; 8 bits per channel is plenty and halves VRAM.
    Image normal = LoadImage("assets/textures/ground_0010_normal_opengl_2k.png");
    ImageFormat(&normal, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
    terrainMaterial.maps[MATERIAL_MAP_NORMAL].texture = UploadFiltered(normal);
    UnloadImage(normal);

    // Pack roughness (R) and ambient occlusion (G) into one texture: one fetch instead of two.
    Image rough = LoadImage("assets/textures/ground_0010_roughness_2k.jpg");
    Image ao = LoadImage("assets/textures/ground_0010_ao_2k.jpg");
    ImageFormat(&rough, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
    ImageFormat(&ao, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
    if (ao.width != rough.width || ao.height != rough.height) ImageResize(&ao, rough.width, rough.height);
    unsigned char* r = (unsigned char*)rough.data;
    const unsigned char* a = (const unsigned char*)ao.data;
    for (int i = 0; i < rough.width * rough.height; ++i) {
        r[i * 4 + 1] = a[i * 4 + 0];
        r[i * 4 + 2] = 0;
        r[i * 4 + 3] = 255;
    }
    terrainMaterial.maps[MATERIAL_MAP_ROUGHNESS].texture = UploadFiltered(rough);
    UnloadImage(rough);
    UnloadImage(ao);

    terrainLayers = LoadTerrainLayers(512);

    terrainTexturesLoaded = true;
}

// (#3713) The biome's haze over the frame fog: colour pulled by day and air (GUESS: blend), density
// multiplier adding the atmosphere's base haze share. Keys absent: nothing changes.
static void ApplyBiomeHaze(Vector3* fog, float* density, const BiomeVariantDef& d, float day, float atmDensity) {
    if (d.fogColor[0] >= 0.0f) {
        const Vector3 tint = Vector3Lerp(*fog, { d.fogColor[0], d.fogColor[1], d.fogColor[2] }, day);
        *fog = Vector3Lerp(*fog, tint, atmDensity);
    }
    if (d.fogDensity >= 0.0f)
        *density += d.fogDensity * atmDensity / 35000.0f; // base haze scale: ~35 km to fade a third
}

// (#3713) Aerial-perspective view-distance scale (Unreal SkyAtmosphere): scales the atmosphere's haze
// share of the frame fog, so it reads thicker from altitude. 1 = today's picture (bit-identical).
static float AerialHazeShare(float atmDensity, float viewScale) {
    return atmDensity * std::clamp(viewScale, 0.0f, 8.0f) / 35000.0f; // base haze scale: ~35 km to fade a third
}

// (#4854) per-frame GetShaderLocation count in the sky setup. Mirrors the haze loop and dome
// block of Scene::drawScene; update together.
static int SkyHazeShaderLookups(bool hazeLut) { return 1 + (hazeLut ? 4 : 0); } // skyHaze + 4 LUT uniforms
static int SkyDomeLookups(bool skyLut) { return 15 + (skyLut ? 8 : 0); }        // 12 sun/cloud + skyPhys/skyViewLut/skyTransLut + 8 LUT extras

// (#939) Tree-depth uniform locations, once per program and hot-reload generation (a reload may keep the id).
struct TreeDepthLocs {
    unsigned int prog = 0, gen = 0;
    int viewProj = -1, time = -1, model = -1, fade = -1, viewPos = -1, farForest = -1, variation = -1;
};
template <class Lookup>
static TreeDepthLocs& TreeDepth_Locs(Shader& ts, Lookup lookup) {
    static TreeDepthLocs c;
    if (c.prog != ts.id || c.gen != g_hotShaderGen) {
        c.prog = ts.id;
        c.gen = g_hotShaderGen;
        c.viewProj = lookup(ts, "matViewProj");
        c.time = lookup(ts, "time");
        c.model = lookup(ts, "matModel");
        c.fade = lookup(ts, "fadeEnd");
        c.viewPos = lookup(ts, "viewPos");
        c.farForest = lookup(ts, "farForest");
        c.variation = lookup(ts, "treeVariationOff");
    }
    return c;
}

// (#939) true = the value changed since the last call (the caller must SetShaderValue), false = skip. Pure, no GL.
template <class T>
bool UniformGateSet(T& last, const T& v) {
    if (last == v) return false;
    last = v;
    return true;
}

// (#939) Uniform locations per water program (water.shader, waterSurface.shader), keyed by program id:
// a reload hands in a new program, so the stale entry is refetched. Pattern of BiomeTint_Bind.
struct WaterLocs {
    unsigned int prog = 0, gen = 0;
    int viewPos = -1, sunDir = -1, skyColor = -1, fogColor = -1, fogDensity = -1, time = -1;
    int ssrOn = -1, farCalm = -1, thickOn = -1, filmDrape = -1, causticsOn = -1;
    int ssrColor = -1, ssrDepth = -1, ssrSize = -1, ssrViewProj = -1;
    int texOrigin = -1, clipMax = -1, sunOccluder = -1, hfMode = -1;
    int vSsrOn = -1, vFarCalm = -1, vThickOn = -1, vFilmDrape = -1, vCausticsOn = -1; // -1 sentinel: the switches are 0/1
};
static WaterLocs g_waterLocs[2];
static WaterLocs& WaterLocsFor(Shader& s) {
    for (WaterLocs& w : g_waterLocs) if (w.prog == s.id && w.gen == g_hotShaderGen) return w;
    // A miss: a new program, or the same id after a hot reload (stale locations and stale switch values: refetch, re-set).
    WaterLocs* slot = nullptr;
    for (WaterLocs& w : g_waterLocs) if (w.prog == s.id) slot = &w;
    static int next = 0;
    if (!slot) slot = &g_waterLocs[next++ % 2];
    WaterLocs& w = *slot;
    w = WaterLocs{};
    w.prog = s.id;
    w.gen = g_hotShaderGen;
    w.viewPos = GetShaderLocation(s, "viewPos");
    w.sunDir = GetShaderLocation(s, "sunDir");
    w.skyColor = GetShaderLocation(s, "skyColor");
    w.fogColor = GetShaderLocation(s, "fogColor");
    w.fogDensity = GetShaderLocation(s, "fogDensity");
    w.time = GetShaderLocation(s, "time");
    w.ssrOn = GetShaderLocation(s, "ssrOn");
    w.farCalm = GetShaderLocation(s, "farCalm");
    w.thickOn = GetShaderLocation(s, "thickOn");
    w.filmDrape = GetShaderLocation(s, "filmDrape");
    w.causticsOn = GetShaderLocation(s, "causticsOn");
    w.ssrColor = GetShaderLocation(s, "ssrColor");
    w.ssrDepth = GetShaderLocation(s, "ssrDepth");
    w.ssrSize = GetShaderLocation(s, "ssrSize");
    w.ssrViewProj = GetShaderLocation(s, "ssrViewProj");
    w.texOrigin = GetShaderLocation(s, "chunkTexOrigin");
    w.clipMax = GetShaderLocation(s, "chunkClipMax");
    w.sunOccluder = GetShaderLocation(s, "sunOccluder");
    w.hfMode = GetShaderLocation(s, "hfMode");
    return w;
}

void Scene::drawScene(int gamestate) {
    if (!isActive) return;
    if (Headless()) { ++gHeadlessSkippedDraws; return; } // #311: no GPU work at all (the bench camera is set by the tests)
    opaqueDrawn = 0; // (#4839) reset each frame
    PROFILE_FUNCTION();
    ++gUniformFrame; // (#4854) per-item uniform locations are fetched afresh each frame

    // --- Hot reload: only touches the GPU when a shader file actually changed ---
    if (lighting.reloadIfChanged()) applyLightingShader();
    if (depth.reloadIfChanged()) depthMaterial.shader = depth.shader;
    water.reloadIfChanged();
    if (Fluid::SurfaceDrawOn()) waterSurface.reloadIfChanged();
    grass.reloadIfChanged();
    trees.reloadIfChanged();
    treeDepth.reloadIfChanged();
    farSphere.reloadIfChanged();
    parts.reloadIfChanged();
    atmosphereShader.reloadIfChanged();
    if (SkyHalf_On()) skyHalfShader.reloadIfChanged();

    if (IsKeyPressed(KEY_F3)) debugDraw = !debugDraw;

    // --- Update camera first so both passes use this frame's position ---

    if (gamestate == 1 && !benchMode && cameraInputEnabled) customUpdateCamera(&camera);

    // --- Directional light: an orthographic box that follows the camera ---
    // The box centre is snapped to whole shadow-map texels in light space, so moving the camera
    // never slides the texel grid across the terrain (which made shadow edges shimmer/crawl).
    // On a spinning body the ground moves through world space (~105 m/s on Terra's equator): a grid
    // snapped in world space let the terrain slide across the texels every frame and shadow edges
    // crawl. So the grid is snapped in the frame of the body under the camera, and the light's "up"
    // turns with it: the texels then stay put on the ground (bar the sun's own slow motion).
    Planetoid* ground = NearestPlanetoid(*this, camera.position);
    if (ground && ground->flat) ground = nullptr;
    // The shadow light direction is held fixed in the ground's frame and moved in steps (0.12 deg, every ~1.2 s on
    // Terra): following the sun every frame slid the whole texel grid across the ground (~1.5 near texels/s),
    // which showed as shadows rippling and shimmering. Shading still uses the true sun.
    // Moonlight (#224): with the sun well under the horizon and the moon over it, the directional light (and its shadow
    // cascades) follows the moon: cool, a few percent of the sun times its phase. The sky keeps the real sun. The switch
    // happens deep in twilight, where both lights are ~0, so it never pops; the moon's strength rises from there.
    lightDirection = Vector3Normalize(sunDirection);
    moonLight = 0.0f;
    sunEclipse = 1.0f;
    if (Star_Active()) { // (#1273) a moon between the camera and the star covers part of its disc; the home planet is the origin of the star's frame
        const DVec3 eye = DVec3(camera.position) + renderOrigin;
        const DVec3 starPos = Star_Position(WorldTime());
        StarOccluder occ[8];
        int n = 0;
        for (auto& obj : objects) {
            const auto* m = dynamic_cast<const Planetoid*>(obj.get());
            if (!m || m->kind != BodyKind::Moon || n >= 8) continue;
            const double R = (double)m->radius * m->scale;
            if ((eye - m->worldPos).length() < 1.5 * R) continue; // standing on it: its own night is the terrain's shading
            occ[n++] = { m->worldPos, R };
        }
        sunEclipse = (float)Star_VisibilityMany(eye, starPos, Star_Radius(), occ, n);
    }
    if (atmosphere.enabled) {
        const Vector3 rel = Vector3Subtract(camera.position, atmosphere.centre);
        const float d = Vector3Length(rel);
        if (d > 1e-3f) {
            const Vector3 up = Vector3Scale(rel, 1.0f / d);
            const float sSun = Vector3DotProduct(up, lightDirection);
            const float night = std::clamp((-0.04f - sSun) / 0.08f, 0.0f, 1.0f); // ~-2.3 deg .. -6.9 deg
            if (night > 0.0f)
                for (auto& obj : objects) {
                    const auto* m = dynamic_cast<const Planetoid*>(obj.get());
                    if (!m || m->kind != BodyKind::Moon) continue;
                    const Vector3 toMoon = Vector3Normalize(Vector3Subtract(m->position, camera.position));
                    const float sMoon = Vector3DotProduct(up, toMoon);
                    if (sMoon <= 0.02f) continue; // under the horizon
                    // The lit fraction seen from here: (1 - cos(elongation)) / 2 (full opposite the sun).
                    moonPhase = 0.5f * (1.0f - Vector3DotProduct(toMoon, Vector3Normalize(sunDirection)));
                    if (night >= 0.5f) {
                        lightDirection = toMoon;
                        moonLight = std::clamp((night - 0.5f) / 0.5f, 0.0f, 1.0f) * std::clamp((sMoon - 0.02f) / 0.1f, 0.0f, 1.0f);
                    }
                    break;
                }
            // RAYLIBGAME_MOON_FORCE=1 (tests, #224): a full moon 45 deg up whenever it is night, wherever the moon really is.
            static const bool forceMoon = getenv("RAYLIBGAME_MOON_FORCE") && getenv("RAYLIBGAME_MOON_FORCE")[0] == '1';
            if (forceMoon && night >= 0.5f) {
                Vector3 east = Vector3CrossProduct({ 0, 1, 0 }, up);
                east = Vector3LengthSqr(east) > 1e-6f ? Vector3Normalize(east) : Vector3{ 1, 0, 0 };
                lightDirection = Vector3Normalize(Vector3Add(up, east));
                moonPhase = 1.0f;
                moonLight = std::clamp((night - 0.5f) / 0.5f, 0.0f, 1.0f);
            }
        }
    }
    {   // RAYLIBGAME_MOON_LOG=1: the moon light's state every ~2 s (#224 tuning)
        static const bool moonLog = getenv("RAYLIBGAME_MOON_LOG") && getenv("RAYLIBGAME_MOON_LOG")[0] == '1';
        static int frame = 0;
        if (moonLog && ++frame % 120 == 0) printf("moon: light %.2f, phase %.2f, %s\n", moonLight, moonPhase, moonLight > 0.0f ? "the moon lights" : "the sun lights (or nothing)");
    }
    Vector3 shadowSun = lightDirection;
    if (ground) {
        const Vector3 trueLocal = ground->dirToLocal(shadowSun);
        if (shadowSunBody != ground->id || Vector3DotProduct(trueLocal, shadowSunLocal) < cosf(0.12f * DEG2RAD)) { shadowSunLocal = trueLocal; shadowSunBody = ground->id; }
        shadowSun = ground->dirToWorld(shadowSunLocal);
    }
    Vector3 upHint = (fabsf(sunDirection.y) > 0.99f) ? Vector3{ 0, 0, 1 } : Vector3{ 0, 1, 0 };
    if (ground) {
        upHint = ground->dirToWorld({ 0, 1, 0 });
        if (fabsf(Vector3DotProduct(upHint, shadowSun)) > 0.99f) upHint = ground->dirToWorld({ 0, 0, 1 });
    }
    // Two cascades (shadow pass below): a sharp near box (shadowNearHalfExtent, ~3 cm texels) and the
    // wide one (shadowHalfExtent, ~20 cm). Each box centre is snapped to whole texels of its own map,
    // in double precision so floating-origin rebases don't jump it.
    auto snapCentre = [&](float halfExtent) {
        const Vector3 f = Vector3Negate(shadowSun);
        const Vector3 r = Vector3Normalize(Vector3CrossProduct(f, upHint));
        const Vector3 u = Vector3CrossProduct(r, f);
        const double texel = 2.0 * halfExtent / (double)SHADOW_MAP_SIZE;
        // Relative to an anchor fixed on the body near the camera (a 256 m grid): about the body's
        // centre, the sun's slow turn (0.1 deg/s on Terra) still swept the grid 60 km out at 105 m/s.
        DVec3 cw = ground ? ground->toLocalD(cameraWorld()) : cameraWorld();
        DVec3 anchor{ 0, 0, 0 };
        if (ground) {
            anchor = { std::floor(cw.x / 256.0) * 256.0, std::floor(cw.y / 256.0) * 256.0, std::floor(cw.z / 256.0) * 256.0 };
            cw = cw - anchor;
        }
        // (#1120) Snapped in absolute body-local coordinates (the anchor's own projection added back in double): about the
        // anchor alone, the grid moved by a fraction of a texel each time the camera crossed into the next 256 m cell (the
        // anchor's jump projected onto the light's axes), a pop of every shadow edge every ~3 s when flying at 88 m/s. The
        // light's direction is held fixed between its 0.12 deg steps, so absolute snapping keeps the texels put on the
        // ground. RAYLIBGAME_SHADOW_ANCHOR_SNAP=1: as before.
        static const bool anchorSnap = getenv("RAYLIBGAME_SHADOW_ANCHOR_SNAP") && getenv("RAYLIBGAME_SHADOW_ANCHOR_SNAP")[0] == '1';
        auto snapAxis = [&](Vector3 worldAxis) {
            const Vector3 a = ground ? ground->dirToLocal(worldAxis) : worldAxis;
            const double base = anchorSnap ? 0.0 : anchor.x * a.x + anchor.y * a.y + anchor.z * a.z;
            const double d = cw.x * a.x + cw.y * a.y + cw.z * a.z;
            const double s = std::floor((d + base) / texel + 0.5) * texel - base;
            return DVec3{ a.x * s, a.y * s, a.z * s };
        };
        const DVec3 snapped = snapAxis(r) + snapAxis(u) + snapAxis(f) + anchor;
        return ((ground ? ground->toWorldD(snapped) : snapped) - renderOrigin).toFloat();
    };
    const Vector3 centre = snapCentre(shadowHalfExtent);
    const Vector3 lightPos = Vector3Add(centre, Vector3Scale(shadowSun, sunDistance));
    if (!lights.empty()) {
        lights[0].position = lightPos;
        lights[0].target = centre;
        const float k = 255.0f * (1.0f - 0.7f * std::clamp(weatherCloud, 0.0f, 1.0f)); // cloud cover dims the sun
        // Low sun (#276): through more air it is dimmer and warmer, Rayleigh-like: transmittance exp(-beta * air mass), the
        // air mass ~ 1 / sin(elevation) (capped near the horizon), scaled by the air at the camera (none in space).
        Vector3 tint = { 1.0f, 1.0f, 1.0f };
        if (atmosphere.enabled) {
            const Vector3 rel = Vector3Subtract(camera.position, atmosphere.centre);
            const float d = Vector3Length(rel);
            const float air = powf(std::clamp(1.0f - (d - atmosphere.radius) / atmosphere.height, 0.0f, 1.0f), 1.5f);
            if (d > 1e-3f && air > 0.0f) {
                const float s = Vector3DotProduct(Vector3Scale(rel, 1.0f / d), Vector3Normalize(sunDirection));
                const float mass = 1.0f / std::max(s, 0.035f) - 1.0f; // 0 overhead, ~28 at the horizon
                tint = { expf(-0.012f * mass * air), expf(-0.032f * mass * air), expf(-0.075f * mass * air) };
            }
        }
        if (moonLight > 0.0f || Vector3DotProduct(lightDirection, Vector3Normalize(sunDirection)) < 0.999f) {
            // The moon (#224): cool and dim (RAYLIBGAME_MOONLIGHT_DIRECT scales it; 0.025 of the sun at full moon).
            static const float direct = getenv("RAYLIBGAME_MOONLIGHT_DIRECT") ? (float)atof(getenv("RAYLIBGAME_MOONLIGHT_DIRECT")) : 0.025f;
            const float m = direct * moonLight * std::clamp(0.15f + 0.85f * moonPhase, 0.0f, 1.0f) * (1.0f - 0.7f * std::clamp(weatherCloud, 0.0f, 1.0f));
            tint = { 0.62f * m, 0.72f * m, 0.95f * m };
            sunColour = tint;
            sunFade = { 1.0f - tint.x, 1.0f - tint.y, 1.0f - tint.z };
        } else {
            tint = Vector3Scale(tint, sunEclipse); // (#1273) an eclipse dims the direct light (the sky and ambient keep their own)
            sunColour = Scene_SunColour(k, tint);
            sunFade = { 1.0f - tint.x, 1.0f - tint.y, 1.0f - tint.z }; // the same tint for grass, trees, parts and instances
        }
    }

    // (#2130) No-render: the camera and the sun's light are this frame's (game code reads them); the passes are skipped.
    if (NoRender()) return;

    // (#2454) The frame's art models, placed before the shadow pass so they cast shadows (artdraw.h).
    gSunScene = this;
    ArtDraw_BeginFrame();
    if (onSubmitModels) onSubmitModels();

    // --- Shadow pass ---
    // Read the light's matrices back from rlgl inside BeginMode3D so the shader's light matrix is
    // exactly what the depth pass rendered with. (DrawMesh overwrites any hand-set "mvp" uniform.)
    const double defaultNear = rlGetCullDistanceNear(), defaultFar = rlGetCullDistanceFar();
    Matrix drawnProj{}; // the last cascade's projection
    // slice >= 0 (#4881): one part of a spread redraw (farshadow.h); slice 0 clears the map.
    auto renderCascade = [&](RenderTexture2D& target, float halfExtent, Vector3 boxCentre, Matrix& outMatrix, bool probe, float distance, bool wide = false, int slice = -1) {
        const bool terrainPass = slice < kFarShadowTerrainSlices;              // -1: everything
        const bool foliagePass = slice < 0 || slice == kFarShadowTerrainSlices; // trees
        Camera3D lightCam = { 0 };
        lightCam.position = Vector3Add(boxCentre, Vector3Scale(shadowSun, distance));
        lightCam.target = boxCentre;
        lightCam.up = upHint;
        lightCam.projection = CAMERA_ORTHOGRAPHIC;
        lightCam.fovy = halfExtent * 2.0f; // raylib ortho: half-height = fovy/2
        BeginTextureMode(target);
            if (slice <= 0) ClearBackground(WHITE);
            BeginMode3D(lightCam);
                const Matrix lightView = rlGetMatrixModelview();
                const Matrix lightProj = rlGetMatrixProjection();
                outMatrix = MatrixMultiply(lightView, lightProj); // raymath order: view, then projection
                drawnProj = lightProj;
                if (probe && shadowProbe) {
                    const Vector3 wp = (shadowProbe() - renderOrigin).toFloat();
                    const Matrix& m = outMatrix;
                    const float x = m.m0 * wp.x + m.m4 * wp.y + m.m8 * wp.z + m.m12, y = m.m1 * wp.x + m.m5 * wp.y + m.m9 * wp.z + m.m13;
                    const Vector2 tx = { (x * 0.5f + 0.5f) * SHADOW_MAP_SIZE, (y * 0.5f + 0.5f) * SHADOW_MAP_SIZE };
                    if (shadowProbeHave) {
                        // Whole-texel jumps are the box re-snapping; the fraction is the ground sliding.
                        const float dx = tx.x - shadowProbeLast.x, dy = tx.y - shadowProbeLast.y;
                        shadowProbeSlide += sqrtf((dx - roundf(dx)) * (dx - roundf(dx)) + (dy - roundf(dy)) * (dy - roundf(dy)));
                    }
                    shadowProbeLast = tx; shadowProbeHave = true;
                }
                // A terrain slice culls to its strip of the box: x' = n x + (n - 1 - 2 slice) in clip space.
                Matrix cullMatrix = outMatrix;
                Vector3 cullCentre = boxCentre;
                float cullRadius = halfExtent * 1.4143f; // the ortho box's corners
                if (slice >= 0 && terrainPass) {
                    constexpr float n = (float)kFarShadowTerrainSlices;
                    const float shift = n - 1.0f - 2.0f * (float)slice;
                    cullMatrix = MatrixMultiply(outMatrix, MatrixMultiply(MatrixScale(n, 1.0f, 1.0f), MatrixTranslate(shift, 0.0f, 0.0f)));
                    const Vector3 right = Vector3Normalize(Vector3CrossProduct(Vector3Negate(shadowSun), upHint));
                    cullCentre = Vector3Add(boxCentre, Vector3Scale(right, -shift * halfExtent / n));
                    cullRadius = halfExtent * sqrtf(1.0f + 1.0f / (n * n));
                }
                const Frustum lightFrustum = Frustum::fromViewProj(cullMatrix);
                RenderContext shadowCtx;
                shadowCtx.depthMaterial = &depthMaterial;
                shadowCtx.frustum = &lightFrustum;
                shadowCtx.renderOrigin = renderOrigin;
                shadowCtx.cullAxisPoint = cullCentre; shadowCtx.cullAxisDir = shadowSun;
                shadowCtx.cullAxisRadius = cullRadius;
                if (terrainPass) {
                    for (const auto& obj : objects) {
                        // (#4881) Vehicle bodies (rockets, contraptions, stations) move against the ground: not into a kept map.
                        if (const auto* p = slice < 0 ? nullptr : dynamic_cast<const Planetoid*>(obj.get()); p && p->vehicle) continue;
                        obj->drawDepthOnly(shadowCtx);
                    }
                    for (const auto& obj : rootObject.children) obj->drawDepthOnly(shadowCtx);
                }
                // (#4881) the cascade's time by caster: terrain and parts here, trees below, art in the cascade's own mark.
                // Splits the GPU time too with RAYLIBGAME_GPU_FINE=1.
                GpuTimer_CpuMark(wide ? "shadow:wide:terrain+parts" : probe ? "shadow:far:terrain+parts" : "shadow:near:terrain+parts");
                // Trees and bushes: the instanced tree vertex shader (same sway) with the depth-only
                // fragment shader.
                if (treeDepth.shader.id > 0 && foliageEnabled && !wide && foliagePass) { // (the wide cascade: terrain and parts only, #138)
                    rlDrawRenderBatchActive();
                    Shader& ts = treeDepth.shader;
                    rlEnableShader(ts.id);
                    auto tdLocs = TreeDepth_Locs(ts, [](const Shader& s, const char* n) { return GetShaderLocation(s, n); });
                    rlSetUniformMatrix(tdLocs.viewProj, outMatrix);
                    const float now = WrappedClock(GameClock(), kSinClockPeriod);
                    rlSetUniform(tdLocs.time, &now, RL_SHADER_UNIFORM_FLOAT, 1);
            Wind_Bind(ts, renderOrigin, 10); // the wind field (#650)
                    RenderContext tctx = shadowCtx;
                    tctx.treeShader = &ts;
                    tctx.treeModelLoc = tdLocs.model;
                    tctx.treeOccluderLoc = tctx.treeBarkLoc = tctx.treeLeafLoc = -1;
                    // Casters fade with the main view's distance fade (tree_depth.fs, #541): from the real camera.
                    tctx.treeFadeLoc = tdLocs.fade;
                    rlSetUniform(tdLocs.viewPos, &camera.position, RL_SHADER_UNIFORM_VEC3, 1);
                    { const float ff = FarForestOn(), tv = TreeVariationOff(); rlSetUniform(tdLocs.farForest, &ff, RL_SHADER_UNIFORM_FLOAT, 1); rlSetUniform(tdLocs.variation, &tv, RL_SHADER_UNIFORM_FLOAT, 1); }
                    for (const auto& obj : objects)
                        if (auto* p = dynamic_cast<Planetoid*>(obj.get()); p && p->isActive && p->trees) {
                            p->trees->setShadowSun(p->dirToLocal(shadowSun));
                            p->trees->draw(*p, tctx, -1, probe ? 1 : 2); // only the casters near this cascade's column
                        }
                    rlDisableShader();
                }
                if (!wide) GpuTimer_CpuMark(probe ? "shadow:far:trees" : "shadow:near:trees"); // (#4881)
                // (#2454) art models, as the trees: the near cascades only. (#4881) Not into a kept map: they move.
                if (!wide && slice < 0) ArtDraw_DrawDepth(outMatrix);
            EndMode3D();
        EndTextureMode();
    };
    // (#4881) A kept map is stored in the ground's frame; its matrix is rebuilt from this frame's pose of the ground.
    auto poseOf = [&](Vector3 boxCentre) {
        FarShadowPose p;
        const DVec3 abs = DVec3(boxCentre) + renderOrigin;
        p.body = ground ? ground->id : 0;
        p.centre = ground ? ground->toLocalD(abs) : abs;
        p.sun = ground ? shadowSunLocal : shadowSun;
        p.up = ground ? ground->dirToLocal(upHint) : upHint;
        return p;
    };
    struct Placed { Vector3 centre, sun, up; };
    auto place = [&](const FarShadowPose& p, Placed& out) {
        const Planetoid* b = p.body ? Planetoid::find(p.body) : nullptr;
        if (p.body && !b) return false;
        out.centre = ((b ? b->toWorldD(p.centre) : p.centre) - renderOrigin).toFloat();
        out.sun = b ? b->dirToWorld(p.sun) : p.sun;
        out.up = b ? b->dirToWorld(p.up) : p.up;
        return true;
    };
    auto keptMatrix = [&](const FarShadowPose& p, float distance, const Matrix& proj, Matrix& out, Matrix* view = nullptr) {
        Placed at;
        if (!place(p, at)) return;
        const Matrix v = MatrixLookAt(Vector3Add(at.centre, Vector3Scale(at.sun, distance)), at.centre, at.up);
        out = MatrixMultiply(v, proj);
        if (view) *view = v;
    };
    if (!gShadowsMinimal) {
    PROFILE_SCOPE("Shadow pass");
    const CascadeClip farClip = CascadeClipFor(shadowFarDistance); // #4840: the far cascade owns 2 km of light distance
    rlSetClipPlanes(farClip.clipNear, farClip.clipFar);
    ++farShadowFrames;
    if (farSpread && farBack.id == 0 && gShadowQuality < 2) {
        farBack = LoadShadowmapRenderTexture(SHADOW_MAP_SIZE, SHADOW_MAP_SIZE);
        farKept = LoadShadowmapRenderTexture(SHADOW_MAP_SIZE, SHADOW_MAP_SIZE);
    }
    if (farSpread && farBack.id > 0 && gShadowQuality < 2) {
        if (!farSched.valid) { BeginTextureMode(shadowMap); ClearBackground(WHITE); EndTextureMode(); } // nothing drawn yet: lit
        const FarShadowPose want = poseOf(centre);
        const FarShadowAction act = FarShadow_Step(farSched, want, FarShadow_CasterVersion(), shadowHalfExtent);
        Placed at;
        if (act.render >= 0 && place(act.pose, at)) {
            const Vector3 sunNow = shadowSun, upNow = upHint;
            shadowSun = at.sun; upHint = at.up;
            Matrix drawn{};
            renderCascade(farBack, shadowHalfExtent, at.centre, drawn, true, farClip.distance, false, act.render);
            shadowSun = sunNow; upHint = upNow;
            farProj = drawnProj; // the same box every time
            if (act.swap) {
                ++farShadowRedraws;
                std::swap(farKept, farBack);
            }
        }
        Matrix farView = MatrixIdentity();
        keptMatrix(farSched.valid ? farSched.front : want, farClip.distance, farProj, lightSpaceMatrix, &farView);
        const Frustum farFrustum = Frustum::fromViewProj(lightSpaceMatrix);
        std::vector<Planetoid*> vehicles; // those with parts in the far box
        if (farSched.valid)
            for (const auto& obj : objects) {
                auto* p = dynamic_cast<Planetoid*>(obj.get());
                if (!p || !p->vehicle || !p->isActive || !p->plots) continue;
                for (const auto& pl : p->plots->plots) {
                    Vector3 c{};
                    float r = 0.0f;
                    if (pl->bounds(c, r) && PlotSphereInFrustum(&farFrustum, Vector3Transform(c, pl->cellModel(*p, renderOrigin)), r + kFreeReachM)) {
                        vehicles.push_back(p);
                        break;
                    }
                }
            }
        const bool movers = !vehicles.empty() || ArtDraw_QueuedCount() > 0;
        if (FarShadow_Compose(farSched, act.swap, movers)) {
            rlDrawRenderBatchActive();
            static bool glChecked = false; // the first copy and draw only: a GL error there shows in every frame's
            if (!glChecked) while (glGetError() != GL_NO_ERROR) {}
            glBindFramebuffer(GL_READ_FRAMEBUFFER, farKept.id);
            glBindFramebuffer(GL_DRAW_FRAMEBUFFER, shadowMap.id);
            glBlitFramebuffer(0, 0, SHADOW_MAP_SIZE, SHADOW_MAP_SIZE, 0, 0, SHADOW_MAP_SIZE, SHADOW_MAP_SIZE, GL_DEPTH_BUFFER_BIT, GL_NEAREST);
            glBindFramebuffer(GL_FRAMEBUFFER, 0);
            if (movers) {
                ++farShadowMovers;
                BeginTextureMode(shadowMap);
                    rlEnableDepthTest();
                    rlSetMatrixProjection(farProj); // for the vehicles' DrawMesh; EndTextureMode resets both
                    rlSetMatrixModelview(farView);
                    RenderContext moverCtx;
                    moverCtx.depthMaterial = &depthMaterial;
                    moverCtx.frustum = &farFrustum;
                    moverCtx.renderOrigin = renderOrigin;
                    for (Planetoid* p : vehicles) p->drawDepthOnly(moverCtx);
                    ArtDraw_DrawDepth(lightSpaceMatrix);
                    rlDisableDepthTest();
                EndTextureMode();
                GpuTimer_CpuMark("shadow:far:movers");
                if (!glChecked) {
                    glChecked = true;
                    printf("far shadow (#4881): movers drawn over a copy of the kept map, GL error 0x%x\n", (unsigned)glGetError());
                }
            }
        }
    } else {
        farSched = FarShadowSched{};
        renderCascade(shadowMap, shadowHalfExtent, centre, lightSpaceMatrix, true, farClip.distance);
        ++farShadowRedraws;
    }
    GpuTimer_Mark("shadow:far"); // (#4879) one mark per cascade; "shadow" below is only what follows them
    const CascadeClip nearClip = CascadeClipFor(sunDistance); // the near cascade keeps its own 500 m distance
    rlSetClipPlanes(nearClip.clipNear, nearClip.clipFar);
    renderCascade(shadowNear, shadowNearHalfExtent, snapCentre(shadowNearHalfExtent), lightSpaceNear, false, nearClip.distance);
    GpuTimer_Mark("shadow:near");
    if (wideShadows && shadowWide.id > 0 && Scene_WideShadowsWanted(gShadowQuality)) { // #138: the wide terrain cascade (#4881: not on Low), with its own depth range, every wideEvery frames
        if (wideFrame++ % std::max(1, wideEvery) == 0) {
            rlSetClipPlanes(1.0, shadowWideDistance * 2.0);
            const Vector3 wideCentre = snapCentre(shadowWideHalfExtent);
            renderCascade(shadowWide, shadowWideHalfExtent, wideCentre, lightSpaceWide, false, shadowWideDistance, true);
            GpuTimer_Mark("shadow:wide");
            widePose = poseOf(wideCentre);
            wideProj = drawnProj;
        } else {
            // A reused map: since it was drawn the ground turned and the floating origin may have moved.
            keptMatrix(widePose, shadowWideDistance, wideProj, lightSpaceWide);
        }
    } else {
        wideFrame = 0; // (#4881) off (Low) or unavailable: the first frame back redraws the wide map, not up to wideEvery-1 stale ones
    }
    GpuTimer_Mark("shadow");
    KickGpu();
    // (#2143) The flush's own segment: no GPU commands, but when the CPU is behind the GPU idles here until the next
    // submission, and that idle time read as ~0.7 ms of "sky" (factory-scale). Its own name keeps it off the next pass.
    GpuTimer_Mark("kick-idle");
    rlSetClipPlanes(defaultNear, defaultFar);
    } else { wideFrame = 0; farSched = FarShadowSched{}; } // (#4881) Minimal: no cascades; back on, both are redrawn at once

    // --- Per-frame lighting uniforms ---
    PROFILE_SCOPE("Main pass");
    Shader& s = lighting.shader;
    SetShaderValueMatrix(s, locLightSpace, lightSpaceMatrix);
    {   // Distant forests: the canopy tint takes over where the real trees fade out.
        const float treeDist = kTreeDrawDistance;
        SetShaderValue(s, GetShaderLocation(s, "treeDistance"), &treeDist, SHADER_UNIFORM_FLOAT);
        { static const float farCheapEnv = getenv("RAYLIBGAME_FAR_CHEAP") ? (float)atof(getenv("RAYLIBGAME_FAR_CHEAP")) : -1.0f; // (#1610 item 4) m; 0 off
          const float farCheap = farCheapEnv >= 0.0f ? farCheapEnv : lodSettings.farCheapFrom; // (#1924) else the preset's
          SetShaderValue(s, GetShaderLocation(s, "farCheapFrom"), &farCheap, SHADER_UNIFORM_FLOAT); }
        const float farForest = FarForestOn();
        SetShaderValue(s, GetShaderLocation(s, "farForest"), &farForest, SHADER_UNIFORM_FLOAT);
        BiomeTint_Bind(s); // (#2032) ground grass and the canopy tint by biome
    }
    // Cascades: the near one's matrix; each cascade's texel in metres and the depth range (the bias
    // is sized from them: a texel's worth along the normal, and a slope term in depth units).
    SetShaderValueMatrix(s, GetShaderLocation(s, "lightSpaceNear"), lightSpaceNear);
    const auto shadowBox = ShadowBoxUniforms(shadowNearHalfExtent, shadowHalfExtent, sunDistance, shadowFarDistance, SHADOW_MAP_SIZE);
    for (const ShadowVecUniform& u : shadowBox) SetShaderValueV(s, GetShaderLocation(s, u.name), u.value, u.type, u.count);
    {   // #138: the wide terrain cascade (its matrix, texel and depth range; off: wideShadowOn 0)
        const int res = gShadowsMinimal ? -1 : SHADOW_MAP_SIZE; // (#4881) -1: no maps, the sun gated by the sky terms
        SetShaderValue(s, locShadowRes, &res, SHADER_UNIFORM_INT);
        const int on = (!gShadowsMinimal && wideShadows && shadowWide.id > 0 && Scene_WideShadowsWanted(gShadowQuality)) ? 1 : 0;
        SetShaderValue(s, GetShaderLocation(s, "wideShadowOn"), &on, SHADER_UNIFORM_INT);
        if (on) {
            SetShaderValueMatrix(s, GetShaderLocation(s, "lightSpaceWide"), lightSpaceWide);
            const float wide[2] = { 2.0f * shadowWideHalfExtent / SHADOW_MAP_SIZE, shadowWideDistance * 2.0f - 1.0f };
            SetShaderValue(s, GetShaderLocation(s, "shadowWide"), wide, SHADER_UNIFORM_VEC2);
        }
    }
    SetShaderValue(s, locTexScale, &texScale, SHADER_UNIFORM_FLOAT);
    SetShaderValue(s, locPalette, &materialPalette, SHADER_UNIFORM_INT);
    // Atmosphere: by day near a planet the air hazes distant terrain toward the horizon sky colour and
    // lights shadows a little (sky ambient); both fade with altitude and at night. Under the sea the
    // camera sees a dense dark-blue fog instead.
    const Vector3 sun = Vector3Normalize(sunDirection);
    // The fixed base ambient (1/255) under an atmosphere (#897): it was a night floor (~10/255 on screen) that the moonlight
    // scale could not go under, so 0.25 / 0.12 / 0.06 looked alike. It fades out with the air (the moonlit sky ambient is the
    // night light there) and stays on airless bodies. RAYLIBGAME_AMBIENT_BASE = its strength under the air (A/B: 1 = before).
    static const float baseAmbAir = getenv("RAYLIBGAME_AMBIENT_BASE") ? (float)atof(getenv("RAYLIBGAME_AMBIENT_BASE")) : 0.0f;
    Vector3 effFog = fogColor, effAmbient = ambientColor, skyHorizon = { 0, 0, 0 };
    float effFogDensity = fogDensity, atmDensity = 0.0f;
    Vector3 atmUp = { 0, 1, 0 };
    if (atmosphere.enabled) {
        const Vector3 rel = Vector3Subtract(camera.position, atmosphere.centre);
        const float d = Vector3Length(rel);
        atmUp = d > 1e-3f ? Vector3Scale(rel, 1.0f / d) : Vector3{ 0, 1, 0 };
        const float alt = d - atmosphere.radius;
        atmDensity = powf(std::clamp(1.0f - alt / atmosphere.height, 0.0f, 1.0f), 1.5f);
        effAmbient = Vector3Scale(effAmbient, 1.0f - atmDensity * (1.0f - baseAmbAir));
        const float s = Vector3DotProduct(atmUp, sun);
        // The day sky as atmosphere.fs (#276): full from just before sunrise to just after sunset.
        const float t = std::clamp((s + 0.10f) / 0.12f, 0.0f, 1.0f);
        const float day = t * t * (3.0f - 2.0f * t);
        const float glow = expf(-(s * s) / (2.0f * 0.07f * 0.07f)); // the twilight glow: the haze takes some of its warmth
        skyHorizon = Vector3Lerp(Vector3Scale({ 0.35f, 0.53f, 0.83f }, day), Vector3Scale({ 0.62f, 0.36f, 0.22f }, std::max(day, 0.35f)), 0.35f * glow); // linear horizon sky
        effFog = Vector3Add(effFog, Vector3Scale(skyHorizon, atmDensity));
        effFogDensity += AerialHazeShare(atmDensity, atmosphere.hazeViewScale); // (#3713) aerial scale on the atmosphere share
        effAmbient = Vector3Add(effAmbient, Vector3Scale(skyHorizon, 0.06f * atmDensity));
        // Moonlight (#369): a cool moonlit-sky ambient that fades in as the sun goes down (the hemisphere ambient makes it
        // come from above; fragSky keeps it out of buried ground). User 2026-11-14: the first strength (1.0) read almost as
        // daylight; the old nights (0) were a little too dark: open ground dim, unlit interiors near black. RAYLIBGAME_MOONLIGHT
        // scales it (1 = the first strength, 0 = the old nights).
        static const float moonScale = getenv("RAYLIBGAME_MOONLIGHT") ? (float)atof(getenv("RAYLIBGAME_MOONLIGHT")) : 0.06f; // (#1166: 0.09 -> 0.06, user: "could still be darker"; #897: 0.25 read too bright, user 2026-11-18; #1117: 0.12 -> 0.09, nights a little darker, user 2026-11-20)
        effAmbient = Vector3Add(effAmbient, Vector3Scale({ 0.055f, 0.07f, 0.105f }, (1.0f - day) * atmDensity * moonScale * (1.0f - 0.5f * moonLight))); // half of it while the moon lights directly (#224)
        // Weather: cloud cover greys the haze and lifts the (diffuse) ambient a little; ground fog
        // thickens the haze near the ground.
        const Vector3 grey = Vector3Scale({ 0.30f, 0.32f, 0.35f }, day);
        effFog = Vector3Lerp(effFog, Vector3Scale(grey, atmDensity), weatherCloud * 0.6f);
        effFogDensity += atmDensity * (weatherCloud * weatherCloud / 9000.0f + weatherFog / 60.0f);
        effAmbient = Vector3Add(effAmbient, Vector3Scale(grey, 0.05f * weatherCloud * atmDensity));
        // (#1162) A lightning flash lifts the sky's ambient for a moment: a cool white, about twice the day sky's ambient at its
        // peak. The world shaders scale the ambient by the sky they see (fragSky), so caves and interiors stay dark.
        effAmbient = Vector3Add(effAmbient, Vector3Scale({ 0.055f, 0.06f, 0.075f }, std::clamp(lightning, 0.0f, 1.0f) * atmDensity));
        // (#3713) The biome under the camera tints the haze; keys absent: today's fog.
        if (ground) {
            const auto* pf = dynamic_cast<const PlanetField*>(ground->field.get());
            if (pf && !pf->moon) {
                const Vector3 camLocal = ground->toLocal(camera.position);
                const float dl = Vector3Length(camLocal);
                if (dl > 1.0f) {
                    const Vector3 upB = Vector3Scale(camLocal, 1.0f / dl);
                    const int vid = pf->variantAt(upB, pf->elevation(upB));
                    if (vid >= 0 && vid < (int)BiomeVariants().defs.size())
                        ApplyBiomeHaze(&effFog, &effFogDensity, BiomeVariants().defs[vid], day, atmDensity);
                }
            }
        }
        if ((alt < 0.0f && IsUnderwater(*this, camera.position)) || s0world::Underwater(*this, camera.position)) { effFog = { 0.004f, 0.02f, 0.035f }; effFogDensity = 0.06f; } // in the sea (not a dry cave below sea level)
    }
    SetShaderValue(s, locFogColor, &effFog, SHADER_UNIFORM_VEC3);
    SetShaderValue(s, locFogDensity, &effFogDensity, SHADER_UNIFORM_FLOAT);
    {
        const bool underwater = atmosphere.enabled && effFogDensity >= 0.06f;
        const float shell[4] = { atmosphere.centre.x, atmosphere.centre.y, atmosphere.centre.z,
                                 atmosphere.enabled && !underwater ? atmosphere.radius + atmosphere.hazeHeight : 0.0f };
        SetShaderValue(s, locFogShell, shell, SHADER_UNIFORM_VEC4);
    }
    { // (#1591) the game clock for the lava crust's pulse (looked up per shader: it hot-reloads)
        static unsigned int timeFor = 0; static int locTime = -1;
        if (timeFor != s.id) { timeFor = s.id; locTime = GetShaderLocation(s, "time"); }
        const float now = WrappedClock(GameClock(), kSinClockPeriod);
        if (locTime >= 0) SetShaderValue(s, locTime, &now, SHADER_UNIFORM_FLOAT);
    }
    // Hemisphere ambient (#130): the local up at the camera, or zero (off: flat ambient; RAYLIBGAME_HEMI=0 for A/B).
    static const bool hemiOff = getenv("RAYLIBGAME_HEMI") && getenv("RAYLIBGAME_HEMI")[0] == '0';
    const Vector3 hemiUp = atmosphere.enabled && !hemiOff ? atmUp : Vector3{ 0, 0, 0 };
    SetShaderValue(s, GetShaderLocation(s, "ambientUp"), &hemiUp, SHADER_UNIFORM_VEC3);
    { static const int bounce = (getenv("RAYLIBGAME_BOUNCE") && getenv("RAYLIBGAME_BOUNCE")[0] == '0') ? 0 : 1; SetShaderValue(s, GetShaderLocation(s, "bounceOn"), &bounce, SHADER_UNIFORM_INT); } // (#898) A/B
    const float ambient[4] = { effAmbient.x, effAmbient.y, effAmbient.z, 1.0f };
    SetShaderValue(s, locAmbient, ambient, SHADER_UNIFORM_VEC4);
    { static const int dbgSky = getenv("RAYLIBGAME_SHOW_SKY") ? atoi(getenv("RAYLIBGAME_SHOW_SKY")) : 0; SetShaderValue(s, GetShaderLocation(s, "debugSky"), &dbgSky, SHADER_UNIFORM_INT); } // (#898)
    { // (#1089) the terrain tool's dig / fill sphere (render space), or none
        float ts[4] = { 0, 0, 0, 0 }, tc[4] = { 0, 0, 0, 0 };
        if (gToolSphere.body && GetTime() - gToolSphere.time < 0.1) {
            const Vector3 c = gToolSphere.body->toWorld(gToolSphere.local);
            ts[0] = c.x; ts[1] = c.y; ts[2] = c.z; ts[3] = gToolSphere.radius;
            tc[0] = gToolSphere.color.r / 255.0f; tc[1] = gToolSphere.color.g / 255.0f; tc[2] = gToolSphere.color.b / 255.0f; tc[3] = gToolSphere.color.a / 255.0f;
        }
        SetShaderValue(s, GetShaderLocation(s, "toolSphere"), ts, SHADER_UNIFORM_VEC4);
        SetShaderValue(s, GetShaderLocation(s, "toolSphereColor"), tc, SHADER_UNIFORM_VEC4);
    }
    { static const float floorAo = getenv("RAYLIBGAME_FOLIAGE_AO") && getenv("RAYLIBGAME_FOLIAGE_AO")[0] == '0' ? 0.0f : (getenv("RAYLIBGAME_FOLIAGE_AO_STRENGTH") ? (float)atof(getenv("RAYLIBGAME_FOLIAGE_AO_STRENGTH")) : 2.0f); SetShaderValue(s, GetShaderLocation(s, "forestFloorAo"), &floorAo, SHADER_UNIFORM_FLOAT); } // (#933 layer 2)
    SetShaderValue(s, locViewPos, &camera.position, SHADER_UNIFORM_VEC3);
    // Upload every slot the shader has, so unused slots are explicitly disabled.
    for (int i = 0; i < MAX_LIGHTS; ++i) {
        if (i < (int)lights.size()) UpdateLightValues(s, lights[i], i);
        else { Light off{}; UpdateLightValues(s, off, i); }
    }
    // (#4845) The sun's / moon's colour in float over slot 0's 8-bit one (moonlight is only a few 1/255 steps).
    const float sunRgba[4] = { sunColour.x, sunColour.y, sunColour.z, 1.0f };
    SetShaderValue(s, GetShaderLocation(s, "lights[0].color"), sunRgba, SHADER_UNIFORM_VEC4);

    // --- Main pass ---
    int drawCalls = 0;
    // Reverse-Z float depth (#135): one depth range from centimetres to infinity, so the far / mid / near
    // passes below collapse into one (no depth clears, no near/far plane juggling).
    // #142: the physical sky's look-up tables (on by default; RAYLIBGAME_SKY_PHYS=0: off), rebuilt as the camera height and the sun move.
    if (atmosphere.enabled && SkyPhys_On())
        SkyPhys_Update(atmosphere.radius, atmosphere.radius + atmosphere.height, Vector3Distance(camera.position, atmosphere.centre), Vector3DotProduct(atmUp, sun));
    GpuTimer_Mark("sky:luts"); // (#2143) the sky's parts apart
    int skyLocs = 0; // (#4854) sky uniform lookups this frame
    {   // #142: the physical haze colour on lit surfaces (skyphys_haze.glsl): its LUT (#819) on unit 15, by the air and weather.
        PROFILE_SCOPE("sky haze uniforms"); // (#4854)
        const unsigned lut = atmosphere.enabled ? SkyPhys_HazeTexture() : 0;
        const bool underwaterFog = effFogDensity >= 0.06f;
        const float haze = lut && !underwaterFog ? atmDensity * (1.0f - 0.6f * std::clamp(weatherCloud, 0.0f, 1.0f)) : 0.0f;
        constexpr int kSkyUnit = 15; // past local lights (13, 14), terrain detail (12), layers (11), wind (10)
        if (lut) { rlActiveTextureSlot(kSkyUnit); rlEnableTexture(lut); rlActiveTextureSlot(0); }
        frameSkyHaze = [haze, lut, atmUp, sun, kSkyUnit](Shader& sh) {
            SetShaderValue(sh, GetShaderLocation(sh, "skyHaze"), &haze, SHADER_UNIFORM_FLOAT);
            if (!lut) return;
            SetShaderValue(sh, GetShaderLocation(sh, "skyHazeLut"), &kSkyUnit, SHADER_UNIFORM_INT);
            SetShaderValue(sh, GetShaderLocation(sh, "skyHazeUp"), &atmUp, SHADER_UNIFORM_VEC3);
            SetShaderValue(sh, GetShaderLocation(sh, "skyHazeSun"), &sun, SHADER_UNIFORM_VEC3);
            const float tint = SkyPhys_Tint();
            SetShaderValue(sh, GetShaderLocation(sh, "skyPhysTint"), &tint, SHADER_UNIFORM_FLOAT);
        };
        for (HotShader* hs : { &lighting, &trees, &water, &parts, &waterSurface }) {
            Shader& sh = hs->shader;
            if (hs == &waterSurface && sh.id == 0) continue; // not loaded: its switches are off (#3451)
            skyLocs += SkyHazeShaderLookups(lut != 0); // (#4854)
            frameSkyHaze(sh);
        }
    }
    const bool revZ = SceneTarget_Available() && SceneTarget_Begin(clearColor); // false (e.g. a failed resize): old passes
    BeginMode3D(camera);
    if (revZ) {
        SceneTarget_ApplyProjection();
        // Contact shadows (#137): the sun in view space; strength by day (fading in as the sun clears the horizon), less
        // under cloud (the sun is dimmer), none by moonlight.
        const Matrix view = rlGetMatrixModelview();
        const Vector3 sunN = Vector3Normalize(sunDirection);
        const Vector3 sunView = Vector3Subtract(Vector3Transform(sunN, view), Vector3Transform({ 0, 0, 0 }, view));
        const float elev = Vector3DotProduct(atmUp, sunN);
        const float te = std::clamp((elev - 0.02f) / 0.14f, 0.0f, 1.0f);
        // Overcast keeps half of it (#137; it was cut to a fifth). Stronger than 0.4 speckles grass (the march's jitter
        // against thin blades); the grounding term in the SSAO pass carries the base-of-object darkening instead.
        const float strength = moonLight <= 0.0f ? 0.4f * te * te * (3.0f - 2.0f * te) * (1.0f - 0.5f * std::clamp(weatherCloud, 0.0f, 1.0f)) : 0.0f;
        SceneTarget_SetContact(sunView, strength);
        SceneTarget_SetHiZView(MatrixMultiply(view, SceneTarget_PlainProjection())); // #134: the view this frame's depth is drawn with (no TAA jitter, #3410)
        if (SceneTarget_TaaJitterOn()) {   // (#3410, B1) the previous camera, kept in the ground body's frame (not render space: the origin moves)
            const Matrix plain = SceneTarget_PlainProjection();
            const Taa::Pose cur = Taa::PoseFromView(view, camera.position, plain.m0, plain.m5, plain.m14);
            const Taa::Stored& prev = SceneTarget_TaaPrevious();
            const bool sameBody = prev.valid && prev.body == (ground ? ground->id : 0ull); // SOI change, landing, leaving: no history
            const Taa::Pose prevNow = sameBody ? Taa::PoseNow(prev, ground, renderOrigin) : Taa::Pose{};
            SceneTarget_TaaFrame(cur, sameBody ? &prevNow : nullptr, Taa::Store(ground, renderOrigin, cur), GetFrameTime());
        }
    }
        GpuTimer_Mark("sky:target");
        rlDisableBackfaceCulling();
        rlDisableDepthMask();
        if (drawSkybox) DrawModel(skybox, (Vector3){0, 0, 0}, 1.0f, WHITE); // skybox.vs strips translation and scales the cube
        GpuTimer_Mark("sky:stars");
        // (#4884) RAYLIBGAME_SKY_AFTER_OPAQUE=1 (A/B, default off): the dome is drawn after the opaque pass (before the SSR
        // resolve), where the depth test rejects it behind terrain, instead of over the whole screen first.
        static const bool skyAfterOpaque = EnvFlag("RAYLIBGAME_SKY_AFTER_OPAQUE");
        const bool skyLate = skyAfterOpaque && revZ && drawSkybox;
        auto drawDome = [&]() {
            // The sky (and the sun disc, also in space) blended over the stars.
            {   // (#4854) the dome's uniform block, timed on its own; the draw below stays outside the zone
                PROFILE_SCOPE("sky dome uniforms");
                Shader& as = atmosphereShader.shader;
                SetShaderValue(as, GetShaderLocation(as, "sunDir"), &sun, SHADER_UNIFORM_VEC3);
                SetShaderValue(as, GetShaderLocation(as, "upDir"), &atmUp, SHADER_UNIFORM_VEC3);
                SetShaderValue(as, GetShaderLocation(as, "density"), &atmDensity, SHADER_UNIFORM_FLOAT);
                const float overcast = std::clamp(weatherCloud, 0.0f, 1.0f) * std::min(1.0f, atmDensity * 3.0f);
                SetShaderValue(as, GetShaderLocation(as, "overcast"), &overcast, SHADER_UNIFORM_FLOAT);
                {   // Clouds: the camera in the planet's frame, and the layer's radius (none without air).
                    const Vector3 rel = Vector3Subtract(camera.position, atmosphere.centre);
                    const Vector3 camLocal = Vector3Add(Vector3Add(Vector3Scale(atmosphere.toLocalX, rel.x), Vector3Scale(atmosphere.toLocalY, rel.y)), Vector3Scale(atmosphere.toLocalZ, rel.z));
                    const float shell = atmosphere.enabled ? atmosphere.radius + atmosphere.cloudHeight : 0.0f;
                    const float cover = std::clamp(weatherCloud, 0.0f, 1.0f);
                    SetShaderValue(as, GetShaderLocation(as, "camLocal"), &camLocal, SHADER_UNIFORM_VEC3);
                    SetShaderValue(as, GetShaderLocation(as, "toLocalX"), &atmosphere.toLocalX, SHADER_UNIFORM_VEC3);
                    SetShaderValue(as, GetShaderLocation(as, "toLocalY"), &atmosphere.toLocalY, SHADER_UNIFORM_VEC3);
                    SetShaderValue(as, GetShaderLocation(as, "toLocalZ"), &atmosphere.toLocalZ, SHADER_UNIFORM_VEC3);
                    SetShaderValue(as, GetShaderLocation(as, "cloudShell"), &shell, SHADER_UNIFORM_FLOAT);
                    SetShaderValue(as, GetShaderLocation(as, "cloudDrift"), &cloudDrift, SHADER_UNIFORM_VEC3);
                    SetShaderValue(as, GetShaderLocation(as, "cloudCover"), &cover, SHADER_UNIFORM_FLOAT);
                    const float bolt[4] = { lightningDir.x, lightningDir.y, lightningDir.z, atmosphere.enabled ? std::clamp(lightning, 0.0f, 1.0f) : 0.0f }; // (#1162)
                    SetShaderValue(as, GetShaderLocation(as, "lightning"), bolt, SHADER_UNIFORM_VEC4);
                }
                {   // #142: the physical sky (the LUT in the dome material's emission slot, as the wide shadow map rides in the terrain's)
                    const unsigned lut = atmosphere.enabled ? SkyPhys_SkyViewTexture() : 0;
                    const float on = lut ? 1.0f : 0.0f;
                    SetShaderValue(as, GetShaderLocation(as, "skyPhys"), &on, SHADER_UNIFORM_FLOAT);
                    as.locs[SHADER_LOC_MAP_EMISSION] = GetShaderLocation(as, "skyViewLut");
                    atmosphereDome.materials[0].maps[MATERIAL_MAP_EMISSION].texture = Texture2D{ lut, 192, 108, 1, PIXELFORMAT_UNCOMPRESSED_R16G16B16A16 };
                    if (lut) {
                        const float dist = Vector3Distance(camera.position, atmosphere.centre), Rt0 = atmosphere.radius + atmosphere.height;
                        const float vh = SkyPhys_LutHeight(atmosphere.radius, Rt0, dist), R = SkyPhys_LutR(), Rt = SkyPhys_LutRt();
                        const float horizon[2] = { atmosphere.radius, std::max(dist, atmosphere.radius + 0.5f) }; // the real horizon (remapped to the shell's)
                        SetShaderValue(as, GetShaderLocation(as, "skyRealHorizon"), horizon, SHADER_UNIFORM_VEC2);
                        const float tint = SkyPhys_Tint(), expo = SkyPhys_Exposure();
                        SetShaderValue(as, GetShaderLocation(as, "skyViewHeight"), &vh, SHADER_UNIFORM_FLOAT);
                        SetShaderValue(as, GetShaderLocation(as, "skyR"), &R, SHADER_UNIFORM_FLOAT);
                        SetShaderValue(as, GetShaderLocation(as, "skyRt"), &Rt, SHADER_UNIFORM_FLOAT);
                        SetShaderValue(as, GetShaderLocation(as, "skyPhysTint"), &tint, SHADER_UNIFORM_FLOAT);
                        SetShaderValue(as, GetShaderLocation(as, "skyPhysExposure"), &expo, SHADER_UNIFORM_FLOAT);
                        // #142 later slices: the limb from orbit and clouds lit from the LUTs (RAYLIBGAME_SKY_LIMB=0 / RAYLIBGAME_SKY_CLOUDS_LUT=0: off)
                        static const float extras[2] = { getenv("RAYLIBGAME_SKY_LIMB") && atoi(getenv("RAYLIBGAME_SKY_LIMB")) == 0 ? 0.0f : 1.0f,
                                                         getenv("RAYLIBGAME_SKY_CLOUDS_LUT") && atoi(getenv("RAYLIBGAME_SKY_CLOUDS_LUT")) == 0 ? 0.0f : 1.0f };
                        SetShaderValue(as, GetShaderLocation(as, "skyExtras"), extras, SHADER_UNIFORM_VEC2);
                        SetShaderValue(as, GetShaderLocation(as, "skyAirTop"), &Rt0, SHADER_UNIFORM_FLOAT);
                    }
                    as.locs[SHADER_LOC_MAP_OCCLUSION] = GetShaderLocation(as, "skyTransLut"); // (the transmittance LUT in the occlusion slot)
                    atmosphereDome.materials[0].maps[MATERIAL_MAP_OCCLUSION].texture = Texture2D{ lut ? SkyPhys_TransmittanceTexture() : 0u, 256, 64, 1, PIXELFORMAT_UNCOMPRESSED_R16G16B16A16 };
                    skyLocs += SkyDomeLookups(lut != 0); // (#4854)
                }
                atmosphereDome.materials[0].shader = as;
            }
            // (#4884) RAYLIBGAME_SKY_HALF: at half resolution and upsampled (the sun disc at full), else plainly.
            if (!SkyHalf_On() || !SkyHalf_Draw(atmosphereDome, skyHalfShader.shader, sun))
                DrawModel(atmosphereDome, (Vector3){ 0, 0, 0 }, 1.0f, WHITE);
        };
        if (drawSkybox && !skyLate) drawDome();
        if (!skyLate) Profiler_Counter("loc lookups: sky", skyLocs); // (#4854; with the late dome it counts at the late draw)
        rlEnableBackfaceCulling();
        rlEnableDepthMask();
        GpuTimer_Mark("sky");
        // Local lights (#139): kept, binned into screen tiles and uploaded now that the view and projection are set.
        LocalLights_Upload(localLights, camera.position);
        LocalLights_Bind(lighting.shader);

        // Far pass: bodies whose nearest possible surface is beyond kFarSplit (the moon, the ring,
        // the planet seen from orbit) are drawn first with clip planes fitted to them, then the depth
        // buffer is cleared for the near pass. One depth range from 0.5 m to 1000 km would leave
        // the near terrain no precision.
        const double kFarSplit = 20000.0;
        std::vector<Object*> farBodies;
        double farMin = 1e30, farMax = 0.0;
        for (const auto& obj : objects) {
            const Planetoid* p = dynamic_cast<const Planetoid*>(obj.get());
            if (!p || !p->field) continue;
            const double d = Vector3Distance(camera.position, p->position);
            const double rMax = p->field->maxRadius() * p->scale, rOcc = p->field->occluderRadius() * p->scale;
            const double dMin = d - rMax;
            if (dMin < kFarSplit) continue;
            // Farthest visible point: over the body's horizon (its occluder) to the tallest peaks.
            const double horizon = sqrt(std::max(0.0, d * d - rOcc * rOcc)) + sqrt(std::max(0.0, rMax * rMax - rOcc * rOcc));
            farBodies.push_back(obj.get());
            farMin = std::min(farMin, dMin);
            farMax = std::max(farMax, std::min(d + rMax, horizon));
        }
        bool farExtra = false;
        if (farExtraRange) { double a, b; if (farExtraRange(a, b)) { farExtra = true; farMin = std::min(farMin, a); farMax = std::max(farMax, b); } }
        RenderContext ctx;
        ctx.terrainMaterial = &terrainMaterial;
        ctx.depthMaterial = &depthMaterial;
        ctx.drawCalls = &drawCalls;
        ctx.chunkOriginLoc = locChunkOrigin;
        ctx.chunkClipLoc = locChunkClip;
        ctx.renderOrigin = renderOrigin;
        ctx.texScale = texScale;
        ctx.terrainLayers = &terrainLayers;
        ctx.terrainLayersLoc = locTerrainLayers;
        ctx.paletteLoc = locPalette;
        ctx.sunOccluderLoc = locSunOccluder;
        ctx.scenePalette = materialPalette;
        ctx.cameraPos = camera.position;
        ctx.sunDir = sun; // far bodies and rings: lit by the real sun (the moon light is for the ground around the player, #224)
        ctx.ambient = effAmbient;
        if (farSphere.shader.id > 0) {
            Shader& fs = farSphere.shader;
            SetShaderValue(fs, GetShaderLocation(fs, "sunDir"), &sun, SHADER_UNIFORM_VEC3); // (#1859 L6: the sun, as their rings; lightDirection is the moon at night)
            SetShaderValue(fs, GetShaderLocation(fs, "viewPos"), &camera.position, SHADER_UNIFORM_VEC3);
            SetShaderValue(fs, GetShaderLocation(fs, "ambient"), &effAmbient, SHADER_UNIFORM_VEC3);
            const float fshell[4] = { atmosphere.centre.x, atmosphere.centre.y, atmosphere.centre.z,
                                      atmosphere.enabled && effFogDensity < 0.06f ? atmosphere.radius + atmosphere.hazeHeight : 0.0f };
            SetShaderValue(fs, GetShaderLocation(fs, "fogColor"), &effFog, SHADER_UNIFORM_VEC3);
            SetShaderValue(fs, GetShaderLocation(fs, "fogDensity"), &effFogDensity, SHADER_UNIFORM_FLOAT);
            SetShaderValue(fs, GetShaderLocation(fs, "fogShell"), fshell, SHADER_UNIFORM_VEC4);
            ctx.farShader = &fs;
        }
        // Foliage lighting (grass, trees): the sun's shadow map and the headlamp, as the terrain gets.
        auto setFoliageLighting = [&](Shader& sh) {
            BiomeTint_Bind(sh); // (#2032) the per-biome tints (grass.fs, trees.fs)
            static UniformLocs<11> cache; // (#4854) this runs once per translucent item
            const int* loc = cache.get(sh, { "shadowMap", "lightSpaceMatrix", "shadowMapNear", "lightSpaceNear", "shadowTexel",
                                             "shadowDepthRange", "shadowMapResolution", "lampPos", "lampTarget", "torchPos", "torchColor" });
            const int slot = 6;
            rlActiveTextureSlot(slot);
            rlEnableTexture(shadowMap.depth.id);
            rlSetUniform(loc[0], &slot, RL_SHADER_UNIFORM_INT, 1);
            rlSetUniformMatrix(loc[1], lightSpaceMatrix);
            const int slotNear = 7;
            rlActiveTextureSlot(slotNear);
            rlEnableTexture(shadowNear.depth.id);
            rlSetUniform(loc[2], &slotNear, RL_SHADER_UNIFORM_INT, 1);
            rlSetUniformMatrix(loc[3], lightSpaceNear);
            for (size_t i = 0; i < shadowBox.size(); ++i) // loc[4], loc[5]: shadowTexel, shadowDepthRange, in the table's order
                rlSetUniform(loc[4 + i], shadowBox[i].value, shadowBox[i].type, shadowBox[i].count);
            const int res = gFoliageSunShadowsOff ? 0 : gShadowsMinimal ? -1 : shadowMap.depth.width; // (#4881) -1: Minimal
            rlSetUniform(loc[6], &res, RL_SHADER_UNIFORM_INT, 1);
            float lamp[4] = { 0, 0, 0, 0 }, target[4] = { 0, 0, 0, 0 };
            if (lights.size() > 1 && lights[1].enabled && lights[1].type == LIGHT_SPOT) {
                lamp[0] = lights[1].position.x; lamp[1] = lights[1].position.y; lamp[2] = lights[1].position.z; lamp[3] = lights[1].color.a / 255.0f;
                target[0] = lights[1].target.x; target[1] = lights[1].target.y; target[2] = lights[1].target.z;
            }
            rlSetUniform(loc[7], lamp, RL_SHADER_UNIFORM_VEC4, 1);
            rlSetUniform(loc[8], target, RL_SHADER_UNIFORM_VEC4, 1);
            float torch[4] = { 0, 0, 0, 0 }, torchCol[4] = { 0, 0, 0, 0 }; // a held torch (#218): lights[3], a point light
            if (lights.size() > 3 && lights[3].enabled && lights[3].type == LIGHT_POINT) {
                torch[0] = lights[3].position.x; torch[1] = lights[3].position.y; torch[2] = lights[3].position.z; torch[3] = std::max(lights[3].target.x, 1.0f);
                torchCol[0] = lights[3].color.r / 255.0f; torchCol[1] = lights[3].color.g / 255.0f; torchCol[2] = lights[3].color.b / 255.0f; torchCol[3] = lights[3].color.a / 255.0f;
            }
            rlSetUniform(loc[9], torch, RL_SHADER_UNIFORM_VEC4, 1);
            rlSetUniform(loc[10], torchCol, RL_SHADER_UNIFORM_VEC4, 1);
            LocalLights_Bind(sh); // lamps, campfires, glowing machines (#139)
            rlActiveTextureSlot(0);
        };
        if (parts.shader.id > 0) {
            Shader& ps = parts.shader;
            const float pshell[4] = { atmosphere.centre.x, atmosphere.centre.y, atmosphere.centre.z,
                                      atmosphere.enabled && effFogDensity < 0.06f ? atmosphere.radius + atmosphere.hazeHeight : 0.0f };
            SetShaderValue(ps, GetShaderLocation(ps, "sunDir"), &lightDirection, SHADER_UNIFORM_VEC3);
            SetShaderValue(ps, GetShaderLocation(ps, "sunFade"), &sunFade, SHADER_UNIFORM_VEC3);
            SetShaderValue(ps, GetShaderLocation(ps, "viewPos"), &camera.position, SHADER_UNIFORM_VEC3);
            SetShaderValue(ps, GetShaderLocation(ps, "ambient"), &effAmbient, SHADER_UNIFORM_VEC3);
            SetShaderValue(ps, GetShaderLocation(ps, "ambientUp"), &hemiUp, SHADER_UNIFORM_VEC3);
            SetShaderValue(ps, GetShaderLocation(ps, "fogColor"), &effFog, SHADER_UNIFORM_VEC3);
            SetShaderValue(ps, GetShaderLocation(ps, "fogDensity"), &effFogDensity, SHADER_UNIFORM_FLOAT);
            SetShaderValue(ps, GetShaderLocation(ps, "fogShell"), pshell, SHADER_UNIFORM_VEC4);
            ctx.partShader = &ps;
            ctx.partOccluderLoc = GetShaderLocation(ps, "sunOccluder");
            ctx.bindSunLighting = setFoliageLighting;
        }
        auto isFar = [&](const Object* o) { return std::find(farBodies.begin(), farBodies.end(), o) != farBodies.end(); };
        const double nearDefault = rlGetCullDistanceNear(), farDefault = rlGetCullDistanceFar();
        // Sea surface material, set up once for the far, mid and near passes.
        auto prepareWater = [&] {
            Shader& ws = water.shader;
            const float now = (float)fmod(GameClock(), 3600.0);
            // The height surface's program (#3451: water.fs with its own vertex stage) gets the same; not loaded: skipped.
            for (Shader* s : { &ws, &waterSurface.shader }) {
                if (s->id == 0) continue;
                WaterLocs& L = WaterLocsFor(*s);
                SetShaderValue(*s, L.viewPos, &camera.position, SHADER_UNIFORM_VEC3);
                SetShaderValue(*s, L.sunDir, &lightDirection, SHADER_UNIFORM_VEC3);
                SetShaderValue(*s, L.skyColor, &skyHorizon, SHADER_UNIFORM_VEC3);
                SetShaderValue(*s, L.fogColor, &effFog, SHADER_UNIFORM_VEC3);
                SetShaderValue(*s, L.fogDensity, &effFogDensity, SHADER_UNIFORM_FLOAT);
                SetShaderValue(*s, L.time, &now, SHADER_UNIFORM_FLOAT);
            }
            ctx.waterSurfaceShader = waterSurface.shader.id ? &waterSurface.shader : nullptr;
            waterMaterial.shader = ws;
            ctx.waterMaterial = &waterMaterial;
            const WaterLocs& Lw = WaterLocsFor(ws);
            ctx.waterTexOriginLoc = Lw.texOrigin;
            ctx.waterClipLoc = Lw.clipMax;
            ctx.waterOccluderLoc = Lw.sunOccluder;
            ctx.waterHandLoc = Lw.hfMode;
        };
        prepareWater();
        static const bool ssrAllowed = EnvFlagOr("RAYLIBGAME_WATER_SSR", true); // #3042
        // The water's copy of the opaque scene as drawn so far (colour and depth, with this view's matrix): resolves it, binds it
        // and sets ssrOn for both water programs, off when `want` is false or there is no copy.
        auto bindWaterCopy = [&](bool want) {
            unsigned sc = 0, sd = 0; int sw = 0, sh = 0;
            const bool ssr = want && SceneTarget_ResolveOpaque(sc, sd, sw, sh);
            const int on = ssr ? 1 : 0;
            if (ssr) {
                rlActiveTextureSlot(16); rlEnableTexture(sc); // units 16-17: 13-14 are the local lights (locallights.cpp), 15 the haze LUT
                rlActiveTextureSlot(17); rlEnableTexture(sd);
                rlActiveTextureSlot(0);
            }
            for (Shader* s : { &water.shader, &waterSurface.shader }) { // the height surface's program too, when loaded (#3451)
                if (s->id == 0) continue;
                Shader& ws = *s;
                WaterLocs& L = WaterLocsFor(ws);
                if (UniformGateSet(L.vSsrOn, on)) SetShaderValue(ws, L.ssrOn, &on, SHADER_UNIFORM_INT);
                if (!ssr) continue;
                const int u13 = 16, u14 = 17;
                const float size[2] = { (float)sw, (float)sh };
                SetShaderValue(ws, L.ssrColor, &u13, SHADER_UNIFORM_INT);
                SetShaderValue(ws, L.ssrDepth, &u14, SHADER_UNIFORM_INT);
                SetShaderValue(ws, L.ssrSize, size, SHADER_UNIFORM_VEC2);
                SetShaderValueMatrix(ws, L.ssrViewProj, MatrixMultiply(rlGetMatrixModelview(), rlGetMatrixProjection()));
            }
        };
        if (!farBodies.empty() || farExtra) {
            if (!revZ) {
                EndMode3D();
                rlSetClipPlanes(std::max(1.0, farMin * 0.9), farMax * 1.05 + 100.0);
                BeginMode3D(camera);
            }
            const Frustum farFrustum = Frustum::fromViewProj(MatrixMultiply(rlGetMatrixModelview(), rlGetMatrixProjection()));
            ctx.frustum = &farFrustum;
            for (Object* o : farBodies) o->draw(ctx);
            // (#5415) The far sea reads its thickness from the depth copy: copy this frame's far terrain first. The texture left
            // from the last frame is normally its end-of-frame depth resolve (Hi-Z, on by default), which holds the sea's own
            // depth: stale by a frame, so the sea over a shallow bed changed from frame to frame. Only when a far body will draw
            // water (drawTransparent's early returns): the resolve is two full-size blits.
            const bool farSea = std::any_of(farBodies.begin(), farBodies.end(), [&](const Object* o) {
                const Planetoid* p = dynamic_cast<const Planetoid*>(o);
                return p && p->isActive && !p->useFarSphere(ctx)
                    && std::any_of(p->drawList.begin(), p->drawList.end(), [](const Chunk* c) { return c->waterMesh.vaoId != 0 && !c->fadeOut; });
            });
            if (farSea) bindWaterCopy(ssrAllowed && revZ);
            BeginWaterStencil(); // the sea too (a planet seen from orbit is a far body)
            rlDisableBackfaceCulling();
            for (Object* o : farBodies) o->drawTransparent(ctx);
            rlEnableBackfaceCulling();
            EndWaterStencil();
            // Translucent ring band, depth-tested against the far bodies. It writes no depth, so with the late dome (#4884) it is
            // drawn after the dome instead, or the dome would blend over it.
            if (drawFarExtra && !skyLate) drawFarExtra(ctx);
            if (!revZ) {
                EndMode3D();
                ClearDepthBuffer();
                rlSetClipPlanes(nearDefault, farDefault);
                BeginMode3D(camera);
            }
            GpuTimer_Mark("far");
        }


        // Trees and bushes: one instanced draw per variant per body. The mid pass draws the simple
        // far meshes (trees reach kTreeDrawDistance, past the near/mid split); the near pass draws them all.
        auto drawTrees = [&](int onlyLod) {
            if (trees.shader.id <= 0 || !foliageEnabled) return;
            rlDrawRenderBatchActive();
            Shader& ts = trees.shader;
            rlEnableShader(ts.id);
            const Matrix vp = MatrixMultiply(rlGetMatrixModelview(), rlGetMatrixProjection());
            rlSetUniformMatrix(GetShaderLocation(ts, "matViewProj"), vp);
            const float now = WrappedClock(GameClock(), kSinClockPeriod);
            const float shell[4] = { atmosphere.centre.x, atmosphere.centre.y, atmosphere.centre.z,
                                     atmosphere.enabled && effFogDensity < 0.06f ? atmosphere.radius + atmosphere.hazeHeight : 0.0f };
            rlSetUniform(GetShaderLocation(ts, "sunDir"), &lightDirection, RL_SHADER_UNIFORM_VEC3, 1);
            rlSetUniform(GetShaderLocation(ts, "sunFade"), &sunFade, RL_SHADER_UNIFORM_VEC3, 1);
            rlSetUniform(GetShaderLocation(ts, "viewPos"), &camera.position, RL_SHADER_UNIFORM_VEC3, 1);
            { const float ff = FarForestOn(), tv = TreeVariationOff(); rlSetUniform(GetShaderLocation(ts, "farForest"), &ff, RL_SHADER_UNIFORM_FLOAT, 1); rlSetUniform(GetShaderLocation(ts, "treeVariationOff"), &tv, RL_SHADER_UNIFORM_FLOAT, 1); }
            rlSetUniform(GetShaderLocation(ts, "ambient"), &effAmbient, RL_SHADER_UNIFORM_VEC3, 1);
            rlSetUniform(GetShaderLocation(ts, "ambientUp"), &hemiUp, RL_SHADER_UNIFORM_VEC3, 1);
            rlSetUniform(GetShaderLocation(ts, "fogColor"), &effFog, RL_SHADER_UNIFORM_VEC3, 1);
            rlSetUniform(GetShaderLocation(ts, "fogDensity"), &effFogDensity, RL_SHADER_UNIFORM_FLOAT, 1);
            rlSetUniform(GetShaderLocation(ts, "fogShell"), shell, RL_SHADER_UNIFORM_VEC4, 1);
            rlSetUniform(GetShaderLocation(ts, "time"), &now, RL_SHADER_UNIFORM_FLOAT, 1);
            Wind_Bind(ts, renderOrigin, 10); // the wind field (#650)
            setFoliageLighting(ts);
            RenderContext tctx = ctx;
            tctx.treeShader = &ts;
            tctx.treeModelLoc = GetShaderLocation(ts, "matModel");
            tctx.treeOccluderLoc = GetShaderLocation(ts, "sunOccluder");
            tctx.treeFadeLoc = GetShaderLocation(ts, "fadeEnd");
            tctx.treeBarkLoc = GetShaderLocation(ts, "barkTint");
            tctx.treeLeafLoc = GetShaderLocation(ts, "leafTint");
            // The fade at the draw distance as for grass (#141, #252): alpha-to-coverage under MSAA, dither otherwise.
            const int samples = SceneSamples(); // the window's (= the scene target's) sample count, read once
            const float a2c = samples > 1 ? 1.0f : 0.0f;
            rlSetUniform(GetShaderLocation(ts, "alphaToCoverage"), &a2c, RL_SHADER_UNIFORM_FLOAT, 1);
            if (a2c > 0.0f) { rlDisableColorBlend(); glad_glEnable(0x809E); }    // GL_SAMPLE_ALPHA_TO_COVERAGE
            for (const auto& obj : objects)
                if (auto* p = dynamic_cast<Planetoid*>(obj.get()); p && !isFar(p) && p->trees) p->trees->draw(*p, tctx, onlyLod);
            rlDrawRenderBatchActive();
            if (a2c > 0.0f) { glad_glDisable(0x809E); rlEnableColorBlend(); }
            rlDisableShader();
        };

        // Mid pass: near bodies' terrain and sea beyond kNearSplit, in their own depth range, then a
        // depth clear for the close range. One 0.5 m .. 60 km range resolved only ~12 m of depth at
        // 10 km, so far LOD seams and shorelines z-fought. Chunks straddling the split are drawn in
        // both passes; each pass clips to its range (and frustum-culls chunks outside it).
        const double kNearSplit = 2000.0;
        if (!revZ) {
            EndMode3D();
            rlSetClipPlanes(kNearSplit * 0.9, farDefault);
            BeginMode3D(camera);
            const Frustum midFrustum = Frustum::fromViewProj(MatrixMultiply(rlGetMatrixModelview(), rlGetMatrixProjection()));
            ctx.frustum = &midFrustum;
            for (const auto& obj : objects) if (obj && !isFar(obj.get())) obj->draw(ctx);
            if (drawPassExtra) drawPassExtra(ctx, true);  // ring rocks (instances)
            rlDisableBackfaceCulling();
            BeginWaterStencil();
            for (const auto& obj : objects) if (obj && !isFar(obj.get())) obj->drawTransparent(ctx);
            EndWaterStencil();
            rlEnableBackfaceCulling();
            EndMode3D();
            ClearDepthBuffer();
            rlSetClipPlanes(nearDefault, kNearSplit);
            BeginMode3D(camera);
            GpuTimer_Mark("mid");
            KickGpu();
        }

        const Frustum viewFrustum = Frustum::fromViewProj(MatrixMultiply(rlGetMatrixModelview(), SceneTarget_PlainProjection())); // culling: no TAA jitter (#3410)
        ctx.terrainMaterial = &terrainMaterial;
        ctx.depthMaterial = &depthMaterial;
        ctx.frustum = &viewFrustum;
        // Trees first (#133): they cover much of the ground in forests, so the costly terrain shader is then
        // rejected by the depth test under the canopy instead of shading ground the trees paint over.
        drawTrees(-1);
        GpuTimer_Mark("trees");
        for (const auto& obj : objects) if (obj && !isFar(obj.get())) obj->draw(ctx);
        GpuTimer_Mark("terrain"); // after "parts" (world.cpp): the bodies' chunks
        for (const auto& obj : rootObject.children) if (obj) obj->draw(ctx);
        GpuTimer_Mark("objects");
        if (drawPassExtra) drawPassExtra(ctx, revZ); // one pass: it also rebuilds (the mid pass did)
        GpuTimer_Mark("near");
        KickGpu();

        // Foliage: grass tufts on near chunks (instanced; one draw per chunk with grass in range).
        if (grass.shader.id > 0 && foliageEnabled && grassEnabled) {
            rlDrawRenderBatchActive();
            Shader& gs = grass.shader;
            rlEnableShader(gs.id);
            const Matrix vp = MatrixMultiply(rlGetMatrixModelview(), rlGetMatrixProjection());
            rlSetUniformMatrix(GetShaderLocation(gs, "matViewProj"), vp);
            const float now = WrappedClock(GameClock(), kSinClockPeriod);
            const float fadeEnd = kGrassDrawDistance;
            const float shell[4] = { atmosphere.centre.x, atmosphere.centre.y, atmosphere.centre.z,
                                     atmosphere.enabled && effFogDensity < 0.06f ? atmosphere.radius + atmosphere.hazeHeight : 0.0f };
            rlSetUniform(GetShaderLocation(gs, "sunDir"), &lightDirection, RL_SHADER_UNIFORM_VEC3, 1);
            rlSetUniform(GetShaderLocation(gs, "sunFade"), &sunFade, RL_SHADER_UNIFORM_VEC3, 1);
            rlSetUniform(GetShaderLocation(gs, "viewPos"), &camera.position, RL_SHADER_UNIFORM_VEC3, 1);
            rlSetUniform(GetShaderLocation(gs, "ambient"), &effAmbient, RL_SHADER_UNIFORM_VEC3, 1);
            rlSetUniform(GetShaderLocation(gs, "ambientUp"), &hemiUp, RL_SHADER_UNIFORM_VEC3, 1);
            rlSetUniform(GetShaderLocation(gs, "fogColor"), &effFog, RL_SHADER_UNIFORM_VEC3, 1);
            rlSetUniform(GetShaderLocation(gs, "fogDensity"), &effFogDensity, RL_SHADER_UNIFORM_FLOAT, 1);
            rlSetUniform(GetShaderLocation(gs, "fogShell"), shell, RL_SHADER_UNIFORM_VEC4, 1);
            rlSetUniform(GetShaderLocation(gs, "time"), &now, RL_SHADER_UNIFORM_FLOAT, 1);
            Wind_Bind(gs, renderOrigin, 10); // the wind field (#650)
            rlSetUniform(GetShaderLocation(gs, "fadeEnd"), &fadeEnd, RL_SHADER_UNIFORM_FLOAT, 1);
            setFoliageLighting(gs);
            RenderContext gctx = ctx;
            gctx.grassShader = &gs;
            gctx.grassModelLoc = GetShaderLocation(gs, "matModel");
            gctx.grassOccluderLoc = GetShaderLocation(gs, "sunOccluder");
            gctx.cameraPos = camera.position;
            // The fade at the edge of the draw distance (#241): under MSAA the fade alpha becomes sample
            // coverage (alpha-to-coverage: smooth, no blending or sorting); single-sampled it falls back
            // to the dithered discard.
            const int samples = SceneSamples(); // the window's (= the scene target's) sample count, read once
            const float a2c = samples > 1 ? 1.0f : 0.0f;
            rlSetUniform(GetShaderLocation(gs, "alphaToCoverage"), &a2c, RL_SHADER_UNIFORM_FLOAT, 1);
            if (a2c > 0.0f) { rlDisableColorBlend(); glad_glEnable(0x809E); }                        // GL_SAMPLE_ALPHA_TO_COVERAGE
            rlDisableBackfaceCulling();
            for (const auto& obj : objects)
                if (auto* p = dynamic_cast<Planetoid*>(obj.get()); p && !isFar(p)) p->drawFoliage(gctx);
            rlEnableBackfaceCulling();
            if (a2c > 0.0f) { glad_glDisable(0x809E); rlEnableColorBlend(); }
            rlDisableShader();
        }
        GpuTimer_Mark("grass");
        KickGpu();
        // Extra drawing (animals, machine details, particles) gets the frame's lighting: sun shadows and the headlamp
        // binder, sun, ambient and fog (InstanceBatch uses them).
        frameLighting = setFoliageLighting;
        frameSun = lightDirection; frameAmbient = effAmbient; frameFog = effFog; frameFogDensity = effFogDensity; frameAmbientUp = hemiUp;
        frameFogShell = { atmosphere.centre.x, atmosphere.centre.y, atmosphere.centre.z, atmosphere.enabled && effFogDensity < 0.06f ? atmosphere.radius + atmosphere.hazeHeight : 0.0f };
        frameFrustum = Frustum::fromViewProj(MatrixMultiply(rlGetMatrixModelview(), rlGetMatrixProjection())); // (#2140) this pass's planes
        // A/B switch: RAYLIBGAME_FRAME_CULL=0 draws these paths as before (distance cuts only).
        static const bool frameCull = [] { const char* e = getenv("RAYLIBGAME_FRAME_CULL"); return !(e && e[0]) || EnvFlag("RAYLIBGAME_FRAME_CULL"); }();
        frameFrustumOn = frameCull;
        // (#4839) The opaque world drawing (animals, machines, avatars, crops: submitted and flushed) runs before the SSR copy and
        // the depth-writing water pass, or the water surface hides what stands in it. onDraw3D keeps the translucent rest.
        if (onDrawOpaque3D) onDrawOpaque3D();
        InstanceBatch_Flush(*this); // anything submitted outside the callback
        ArtDraw_Flush(*this); // (#2454, #4839) the art models submitted before the shadow pass, before the water pass too
        opaqueDrawnBeforeWater = opaqueDrawn; // (#4839) test hook: sampled where the SSR copy and the water begin
        // (#4884) The dome is a cube a few metres from the camera (skybox.vs), so the late draw pins its depth to the far
        // plane (0 in reverse-Z) with the depth range: GEQUAL then keeps it to the pixels nothing opaque wrote depth to.
        if (skyLate) {
            rlDrawRenderBatchActive(); // (#4839) batched opaque geometry writes its depth before the dome tests it
            GpuTimer_Mark("3d:flush");  // (#4839) the flushes above are not charged to "sky"
            int prevFunc = 0x0201; // GL_LESS, only if the query is missing
            if (glad_glGetIntegerv) glad_glGetIntegerv(0x0B74, &prevFunc); // GL_DEPTH_FUNC
            glad_glDepthFunc(0x0206); // GL_GEQUAL
            rlDisableBackfaceCulling();
            rlDisableDepthMask();
            glad_glDepthRange(0.0, 0.0);
            drawDome();
            glad_glDepthRange(0.0, 1.0);
            rlEnableBackfaceCulling();
            rlEnableDepthMask();
            glad_glDepthFunc((unsigned int)prevFunc);
            Profiler_Counter("loc lookups: sky", skyLocs);
            GpuTimer_Mark("sky"); // the dome's segment ends here, so gpu:sky measures it without the ring band
            if (drawFarExtra && (!farBodies.empty() || farExtra)) {
                drawFarExtra(ctx); // the ring band, over the sky as before
                GpuTimer_Mark("far"); // charged to gpu:far, as with the switch off (same-named segments add up)
            }
            KickGpu();
        }

        // (#1164 part 3) Screen-space reflections on the water: the opaque scene so far, resolved, with this view's
        // matrix; the water shader marches its reflected ray through the depth and falls back to the sky. Reverse-Z only
        // (the resolve targets exist there). RAYLIBGAME_WATER_SSR=0: off.
        {
            // (#3446) Opacity and tint from the water's thickness (the depth copy here, else the vertex depth). Same switch as the
            // mesher's depth floor (voxel.cpp): RAYLIBGAME_WATER_THICKNESS=0 is the old shading.
            static const bool thicknessAllowed = !(getenv("RAYLIBGAME_WATER_THICKNESS") && getenv("RAYLIBGAME_WATER_THICKNESS")[0] == '0');
            const int thickOn = thicknessAllowed ? 1 : 0;
            static const int filmDrape = EnvFlag("RAYLIBGAME_WATER_FILM_DRAPE") ? 1 : 0; // (#3420) the edge fade widens to the thickness a pixel spans
            // (#411) Animated Voronoi caustics on the bed through clear shallow water (water.fs). Default OFF
            // until the capture gate passes (12-13 ruling); RAYLIBGAME_WATER_CAUSTICS=1 turns them on for the A/B capture.
            static const bool causticsAllowed = getenv("RAYLIBGAME_WATER_CAUSTICS") && getenv("RAYLIBGAME_WATER_CAUSTICS")[0] == '1';
            const int causticsOn = causticsAllowed ? 1 : 0;
            // (#3448) Wider glint for ripples under a pixel, calmer far reflections (water.fs). RAYLIBGAME_WATER_FAR_HIGHLIGHT=0: as before (A/B).
            static const bool farCalmAllowed = !(getenv("RAYLIBGAME_WATER_FAR_HIGHLIGHT") && getenv("RAYLIBGAME_WATER_FAR_HIGHLIGHT")[0] == '0');
            const int farCalm = farCalmAllowed ? 1 : 0;
            bindWaterCopy(ssrAllowed && revZ);
            for (Shader* s : { &water.shader, &waterSurface.shader }) { // the height surface's program too, when loaded (#3451)
                if (s->id == 0) continue;
                Shader& ws = *s;
                WaterLocs& L = WaterLocsFor(ws);
                if (UniformGateSet(L.vFarCalm, farCalm)) SetShaderValue(ws, L.farCalm, &farCalm, SHADER_UNIFORM_INT);
                if (UniformGateSet(L.vThickOn, thickOn)) SetShaderValue(ws, L.thickOn, &thickOn, SHADER_UNIFORM_INT);
                if (UniformGateSet(L.vFilmDrape, filmDrape)) SetShaderValue(ws, L.filmDrape, &filmDrape, SHADER_UNIFORM_INT);
                if (UniformGateSet(L.vCausticsOn, causticsOn)) SetShaderValue(ws, L.causticsOn, &causticsOn, SHADER_UNIFORM_INT);
            }
        }
        // Transparent pass (sea surfaces) after everything opaque. Depth writes stay on: where LOD
        // nodes overlap, the second copy of the same surface then fails the depth test instead of
        // blending twice. Both faces are drawn (seen from under the water too).
        {
            rlDisableBackfaceCulling();
            BeginWaterStencil();
            for (const auto& obj : objects) if (obj && !isFar(obj.get())) obj->drawTransparent(ctx);
            EndWaterStencil();
            rlEnableBackfaceCulling();
        }

        if (debugDraw) {
            DrawSphere(lightPos, 10.0f, ColorAlpha(RED, 0.5f));
            DrawCubeWires(centre, shadowHalfExtent * 2, shadowHalfExtent * 2, shadowHalfExtent * 2, RED);
            // LOD node bounds, coloured by level (green = finest).
            static const Color levelColors[] = { GREEN, LIME, YELLOW, ORANGE, RED, MAGENTA, PURPLE, VIOLET };
            for (const auto& obj : objects) {
                const Planetoid* p = dynamic_cast<const Planetoid*>(obj.get());
                if (!p) continue;
                for (const Chunk* c : p->drawList) {
                    if (!c->hasMesh()) continue;
                    const float h = c->key.size() * 0.5f * p->scale;
                    const Vector3 ctr = Vector3Transform(Vector3AddValue(c->key.origin(), c->key.size() * 0.5f), p->localTransform());
                    DrawCubeWires(ctr, 2 * h, 2 * h, 2 * h, levelColors[std::min(c->key.level, 7)]);
                }
            }
        }
        GpuTimer_Mark("water");
        if (onDraw3D) onDraw3D();
        // (#2581 PR 2) alpha = translucent coverage, for the composite's AO. A/B: RAYLIBGAME_TRANSLUCENT_COVERAGE=0.
        static const bool coverage = [] { const char* e = getenv("RAYLIBGAME_TRANSLUCENT_COVERAGE"); return !(e && e[0]) || EnvFlag("RAYLIBGAME_TRANSLUCENT_COVERAGE"); }();
        if (coverage && Translucent_Pending() > 0) SceneTarget_ClearCoverage();
        Translucent_Flush(); // (#2581) glass and other translucent items, far to near, over everything opaque and the water
        GpuTimer_Mark("translucent");
        if (SplatRender_Enabled()) { // (#3834) off by default: nothing below runs, no GL call, no allocation
            static bool splatInit = false;
            static DVec3 splatOrigin{}; // the render origin the test cloud's positions are relative to
            if (!splatInit) {
                splatInit = true;
                if (SplatRender_Init()) {
                    const Vector3 fwd = Vector3Normalize(Vector3Subtract(camera.target, camera.position));
                    splatOrigin = renderOrigin;
                    SplatRender_Upload(SplatTestCloud(SplatRender_TestCount(), 3834, Vector3Add(camera.position, Vector3Scale(fwd, 5.0f))));
                }
            }
            SplatRender_Draw(rlGetMatrixModelview(), rlGetMatrixProjection(), (renderOrigin - splatOrigin).toFloat());
        }
        if (onDraw3DLate) onDraw3DLate();
        frameFrustumOn = false;
        frameLighting = nullptr;
        gSunScene = nullptr; // (#4881)
    EndMode3D();
    GpuTimer_Mark("draw3d");
    if (revZ) SceneTarget_End(); // resolve, auto-exposure, tonemap to the window (#131)
    rlSetClipPlanes(nearDefault, farDefault); // the passes above narrowed them
    lastDrawCalls = drawCalls;
    GpuTimer_Mark("tonemap");

    if (debugDraw) {
        // Depth texture preview (red channel = depth), with the hardware compare off while it draws.
        SetShadowCompare(shadowMap.depth.id, false);
        DrawTexturePro(shadowMap.depth,
            (Rectangle){ 0, 0, (float)shadowMap.depth.width, -(float)shadowMap.depth.height },
            (Rectangle){ 10, 100, 300, 300 }, (Vector2){ 0, 0 }, 0.0f, WHITE);
        SetShadowCompare(shadowMap.depth.id, true);
    }
}

void Scene::drawUI(int gamestate) {
    if (!isActive) return;
    RenderContext none;
    // The camera readout only in the F3 debug view (#573); the FPS counter is the game's setting now (#572: main.cpp).
    if (gamestate != 0 && debugDraw) {
        const DVec3 cw = cameraWorld();
        DrawText(TextFormat("Camera: %.1f %.1f %.1f   meshes: %d   [F3] debug",
                 cw.x, cw.y, cw.z, lastDrawCalls), 10, 30, 20, GREEN);
    }
    for (const auto& obj : uiObjects) obj->draw(none);
}

Scene::~Scene() {
    if (skybox.meshCount > 0) {
        UnloadShader(skybox.materials[0].shader);
        SkyCubemap_Release();
        UnloadModel(skybox);
    }
    if (terrainTexturesLoaded) {
        UnloadTexture(terrainMaterial.maps[MATERIAL_MAP_ALBEDO].texture);
        UnloadTexture(terrainMaterial.maps[MATERIAL_MAP_NORMAL].texture);
        UnloadTexture(terrainMaterial.maps[MATERIAL_MAP_ROUGHNESS].texture);
        UnloadTextureArray(terrainLayers);
        TerrainArena_Unload();
        SceneTarget_Unload();
        TerrainGpu_Unload();
    }
    // Free the maps arrays only; shaders and textures are released explicitly here.
    MemFree(terrainMaterial.maps);
    MemFree(depthMaterial.maps);
    lighting.unload();
    SplatRender_Shutdown();
    depth.unload();
    water.unload();
    waterSurface.unload();
    grass.unload();
    trees.unload();
    treeDepth.unload();
    Wind_Unload();
    farSphere.unload();
    parts.unload();
    atmosphereShader.unload();
    skyHalfShader.unload();
    SkyHalf_Unload();
    UnloadShadowmapRenderTexture(shadowMap);
    UnloadShadowmapRenderTexture(shadowNear);
    if (shadowWide.id > 0) UnloadShadowmapRenderTexture(shadowWide);
    if (farBack.id > 0) UnloadShadowmapRenderTexture(farBack);
    if (farKept.id > 0) UnloadShadowmapRenderTexture(farKept);
}

// ---------------------------------------------------------------------------------------------
// Floating origin
// ---------------------------------------------------------------------------------------------

void Scene::syncRenderPositions() {
    auto sync = [this](Object& o) {
        if (!o.hasWorldPos) { o.worldPos = renderOrigin + o.position; o.hasWorldPos = true; }
        o.position = (o.worldPos - renderOrigin).toFloat();
    };
    for (auto& obj : objects) sync(*obj);
    for (auto& obj : rootObject.children) sync(*obj);
}

void Scene::updateFloatingOrigin() {
    const Vector3 c = camera.position;
    if (Vector3Length(c) < originRebaseDistance) { syncRenderPositions(); return; }
    // Shift the origin to the camera; every render-space position moves by -c.
    renderOrigin += DVec3(c);
    camera.position = Vector3Subtract(camera.position, c);
    camera.target = Vector3Subtract(camera.target, c);
    syncRenderPositions();
}

RenderOriginScope::RenderOriginScope(Scene& s, const DVec3& centre) : scene(s), saved(s.renderOrigin) {
    const Vector3 d = (centre - saved).toFloat();
    scene.renderOrigin = centre;
    scene.camera.position = Vector3Subtract(scene.camera.position, d);
    scene.camera.target = Vector3Subtract(scene.camera.target, d);
    // (#1360) the atmosphere's centre is a render-space copy the frame setup took: it moves with the bodies, or code in the
    // scope (a server's survival step for a remote player) measured the air from the server's origin, not the player's
    scene.atmosphere.centre = Vector3Subtract(scene.atmosphere.centre, d);
    scene.syncRenderPositions();
}

RenderOriginScope::~RenderOriginScope() {
    const Vector3 d = (scene.renderOrigin - saved).toFloat();
    scene.renderOrigin = saved;
    scene.camera.position = Vector3Add(scene.camera.position, d);
    scene.camera.target = Vector3Add(scene.camera.target, d);
    scene.atmosphere.centre = Vector3Add(scene.atmosphere.centre, d); // (#1360)
    scene.syncRenderPositions();
}

void Scene::setCameraWorld(DVec3 position, DVec3 target) {
    renderOrigin = position;
    camera.position = { 0, 0, 0 };
    camera.target = (target - position).toFloat();
    syncRenderPositions();
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1360): a RenderOriginScope moves every render-space copy with the origin ----
#include "unit_helpers.h"

// A server steps each remote player in a scope centred on it: the atmosphere's centre (a copy the frame setup took) must
// be in the scope's frame, so a player 60 km from the planet's centre is in the air wherever the server's own origin is.
TEST(RenderOriginScope, TheAtmosphereMovesWithTheOrigin) {
    Scene& world = UnitTest::FieldOnlyScene();
    world.renderOrigin = DVec3{ 0, 0, 0 };
    world.atmosphere.centre = { 0, -80000.0f, 0 }; // the server's origin 80 km above the planet's centre (out of the air)
    const DVec3 player{ 0, -20000.0, 0 };          // a player on the ground, 60 km from the centre
    {
        RenderOriginScope frame(world, player);
        const Vector3 pr = (player - world.renderOrigin).toFloat();
        EXPECT_NEAR(Vector3Distance(pr, world.atmosphere.centre), 60000.0f, 1.0f) << "the player's own distance to the centre";
    }
    EXPECT_NEAR(world.atmosphere.centre.y, -80000.0f, 1.0f) << "restored after the scope";
    world.atmosphere.centre = { 0, 0, 0 };
}

// (#4881) Minimal's probe takes a render-space point: with a non-zero render origin a point under a roof must still read shut.
TEST(SunShut, ProbesTheRenderPointItIsGiven) {
    gSkyProbes = true;
    Planetoid body("sun-shut-test", DVec3{ 0.0, 0.0, 0.0 }, std::make_shared<EmptyField>(1.0f), 1.0f);
    const DVec3 origin{ 990.0, 40.0, -70.0 };
    body.position = (body.worldPos - origin).toFloat();
    body.plots = std::make_unique<PlotSet>();
    Plot* plot = body.plots->plotFor({ 0.0f, 1000.0f, 0.0f }, 0.0f, true);
    ASSERT_NE(plot, nullptr);
    const Int3 b = plot->cellAt(plot->toPlot(Vector3{ 0.0f, 1000.0f, 0.0f }));
    for (int x = -8; x <= 8; ++x)
        for (int z = -8; z <= 8; ++z) ASSERT_GE(plot->place(Part{ PartType::Cube, { b.x + x, b.y + 6, b.z + z }, 0, 0 }), 0);
    auto at = [&](float x) { // render space, x metres along the plot's east
        const Vector3 p = plot->toBody({ (b.x + 0.5f) * kCellSize + x, (b.y + 0.5f) * kCellSize, (b.z + 0.5f) * kCellSize });
        return (DVec3(p) - origin).toFloat();
    };
    EXPECT_GT(SunShutOn(body, at(0.0f), origin), 0.65f) << "under the roof: art.fs gives no sun from 0.65";
    EXPECT_FLOAT_EQ(SunShutOn(body, at(20.0f), origin), 0.0f) << "well beside it";
}

TEST(BiomeFog, DefaultsKeepTheFrameFogAndKeysBlend) {
    const Vector3 base = { 0.10f, 0.20f, 0.30f };
    const float dens = 1.0f / 35000.0f; // the atmosphere's base haze share at sea level
    BiomeVariantDef none;               // the struct's defaults: no fog keys given
    Vector3 fog = base; float d = dens;
    ApplyBiomeHaze(&fog, &d, none, 1.0f, 1.0f);
    EXPECT_FLOAT_EQ(fog.x, base.x); EXPECT_FLOAT_EQ(fog.y, base.y); EXPECT_FLOAT_EQ(fog.z, base.z);
    EXPECT_FLOAT_EQ(d, dens);
    BiomeVariantDef misty;
    misty.fogColor[0] = 0.8f; misty.fogColor[1] = 0.85f; misty.fogColor[2] = 0.9f;
    misty.fogDensity = 2.0f;
    fog = base; d = dens;
    ApplyBiomeHaze(&fog, &d, misty, 1.0f, 1.0f); // full day at sea level: the fog becomes the colour
    EXPECT_NEAR(fog.x, 0.8f, 1e-5f); EXPECT_NEAR(fog.y, 0.85f, 1e-5f); EXPECT_NEAR(fog.z, 0.9f, 1e-5f);
    EXPECT_FLOAT_EQ(d, dens + 2.0f / 35000.0f);
    fog = base; d = dens;
    ApplyBiomeHaze(&fog, &d, misty, 0.0f, 1.0f); // night: the colour stays out, the density still adds
    EXPECT_FLOAT_EQ(fog.x, base.x); EXPECT_FLOAT_EQ(fog.z, base.z);
    EXPECT_FLOAT_EQ(d, dens + 2.0f / 35000.0f);
    fog = base; d = dens;
    ApplyBiomeHaze(&fog, &d, misty, 1.0f, 0.0f); // no air: nothing changes
    EXPECT_FLOAT_EQ(fog.x, base.x); EXPECT_FLOAT_EQ(d, dens);
}

TEST(SkyArt, AerialScaleOneIsTodaysShareAndLargerIsThicker) {
    EXPECT_FLOAT_EQ(AerialHazeShare(1.0f, 1.0f), 1.0f / 35000.0f);
    EXPECT_FLOAT_EQ(AerialHazeShare(1.0f, 2.0f), 2.0f / 35000.0f);
    EXPECT_FLOAT_EQ(AerialHazeShare(1.0f, 0.0f), 0.0f);
    EXPECT_FLOAT_EQ(AerialHazeShare(1.0f, 99.0f), 8.0f / 35000.0f);
    EXPECT_FLOAT_EQ(AerialHazeShare(0.0f, 3.0f), 0.0f);
}

TEST(EnvFlagOr, UnsetOrEmptyKeepsTheDefaultAndTheOffValuesTurnItOff) {
    const char* name = "RAYLIBGAME_UNITTEST_ENVFLAGOR";
    auto setV = [name](const char* v) {
#ifdef _WIN32
        _putenv_s(name, v);
#else
        setenv(name, v, 1);
#endif
    };
#ifndef _WIN32
    unsetenv(name);
    EXPECT_TRUE(EnvFlagOr(name, true)) << "unset: the default";
#endif
    setV(""); // empty = unset
    EXPECT_TRUE(EnvFlagOr(name, true)) << "empty: the default";
    EXPECT_FALSE(EnvFlagOr(name, false));
    for (const char* v : { "0", "false", "off" }) { setV(v); EXPECT_FALSE(EnvFlagOr(name, true)) << v; }
    for (const char* v : { "1", "ON", "01" }) { setV(v); EXPECT_TRUE(EnvFlagOr(name, true)) << v; }
#ifdef _WIN32
    setV("");
#else
    unsetenv(name);
#endif
}

// (#4840) Each cascade owns its light distance: the near one keeps today's 500 m values exactly, the far
// one gets its own 2 km distance instead of clipping casters past ~500 m.
TEST(ShadowCascadeClip, NearKeepsTodaysValuesFarGetsItsOwn) {
    const CascadeClip near500 = CascadeClipFor(500.0f);
    EXPECT_FLOAT_EQ(near500.distance, 500.0f);
    EXPECT_FLOAT_EQ(near500.clipNear, 1.0f);
    EXPECT_FLOAT_EQ(near500.clipFar, 1000.0f);
    EXPECT_FLOAT_EQ(near500.depthRange, 999.0f);
    const CascadeClip far2000 = CascadeClipFor(2000.0f);
    EXPECT_FLOAT_EQ(far2000.distance, 2000.0f);
    EXPECT_FLOAT_EQ(far2000.clipNear, 1.0f);
    EXPECT_FLOAT_EQ(far2000.clipFar, 4000.0f);
    EXPECT_FLOAT_EQ(far2000.depthRange, 3999.0f);
    // FieldOnlyScene is shared by the whole process, so seed the two fields the test checks and read them
    // back through the reference.
    Scene& world = UnitTest::FieldOnlyScene();
    world.sunDistance = 500.0f;
    world.shadowFarDistance = 2000.0f;
    EXPECT_FLOAT_EQ(world.sunDistance, 500.0f);
    EXPECT_FLOAT_EQ(world.shadowFarDistance, 2000.0f);
}

// (#4840) What the foliage and terrain shaders are given matches what shadow.glsl declares: one vec2 each.
TEST(ShadowBoxUniforms, MatchTheShaderDeclarations) {
    std::ifstream f("resources/shadow.glsl");
    ASSERT_TRUE(f.good());
    std::stringstream ss;
    ss << f.rdbuf();
    const std::string glsl = ss.str();
    for (const ShadowVecUniform& u : ShadowBoxUniforms(50.0f, 200.0f, 500.0f, 2000.0f, 2048)) {
        EXPECT_NE(glsl.find(std::string("uniform vec2 ") + u.name + ";"), std::string::npos) << u.name;
        EXPECT_EQ(u.type, SHADER_UNIFORM_VEC2) << u.name;
        EXPECT_EQ(u.count, 1) << u.name << ": count is vec2s, not floats";
        EXPECT_GT(u.value[0], 0.0f) << u.name;
        EXPECT_GT(u.value[1], u.value[0]) << u.name;
    }
    const auto u = ShadowBoxUniforms(50.0f, 200.0f, 500.0f, 2000.0f, 2048);
    EXPECT_FLOAT_EQ(u[1].value[0], 999.0f);
    EXPECT_FLOAT_EQ(u[1].value[1], 3999.0f);
}

// (#4854) The sky lookup counts mirror the haze loop and the dome block.
TEST(SkyLocLookups, MirrorTheSkySetupBlocks) {
    EXPECT_EQ(SkyHazeShaderLookups(false), 1); // skyHaze only (no haze LUT)
    EXPECT_EQ(SkyHazeShaderLookups(true), 5);  // + skyHazeLut/Up/Sun/skyPhysTint
    EXPECT_EQ(SkyDomeLookups(false), 15);      // the unconditional dome lookups
    EXPECT_EQ(SkyDomeLookups(true), 23);       // + the 8 LUT extras
}

TEST(TreeDepthLocs, ResolvedOncePerProgramAndReResolvedOnNewId) {
    int calls = 0;
    Shader sh{}; sh.id = 7;
    auto lookup = [&calls](const Shader&, const char*) { return ++calls; };
    TreeDepthLocs& a = TreeDepth_Locs(sh, lookup);
    EXPECT_EQ(calls, 7);
    EXPECT_NE(a.viewProj, 0);
    TreeDepth_Locs(sh, lookup);
    EXPECT_EQ(calls, 7) << "same program id: no re-query";
    sh.id = 8; // a shader reload swaps the program
    TreeDepth_Locs(sh, lookup);
    EXPECT_EQ(calls, 14) << "a new program id must re-resolve all 7";
    TreeDepth_Locs(sh, lookup);
    EXPECT_EQ(calls, 14);
    ++g_hotShaderGen; // a hot reload that keeps the same program id
    TreeDepth_Locs(sh, lookup);
    EXPECT_EQ(calls, 21) << "same id, new reload generation must re-resolve all 7";
}

TEST(WaterUniformGate, UnchangedValuesSkipTheUpload) {
    int i = -1; // the sentinel WaterLocs uses; the switches are 0/1, never -1
    EXPECT_TRUE(UniformGateSet(i, 1));
    EXPECT_FALSE(UniformGateSet(i, 1)); // unchanged: skip
    EXPECT_TRUE(UniformGateSet(i, 0));  // changed: upload
    EXPECT_EQ(i, 0);
    float f = -1.0f;
    EXPECT_TRUE(UniformGateSet(f, 0.5f));
    EXPECT_FALSE(UniformGateSet(f, 0.5f));
    EXPECT_TRUE(UniformGateSet(f, 0.25f));
    EXPECT_FLOAT_EQ(f, 0.25f);
}

TEST(SunColour, FloatKeepsWhatAByteColourStepped) {
    const Vector3 c = Scene_SunColour(100.5f, { 1.0f, 0.5f, 0.01f });
    EXPECT_FLOAT_EQ(c.x, 100.5f / 255.0f);
    EXPECT_FLOAT_EQ(c.y, 50.25f / 255.0f);
    EXPECT_FLOAT_EQ(c.z, 1.065f / 255.0f);
    EXPECT_FLOAT_EQ(Scene_SunColour(255.0f, { 1.0f, 1.0f, 1.0f }).z, 1.0f); // blue is capped
}

TEST(StartPhases, TimedScopesAddUpInOnePhase) { // (#2433) the raster shader loads
    StartPhases::Clear();
    { const StartPhases::Timed a("shaders-raster-cold", "raster compiles"); }
    { const StartPhases::Timed b("shaders-raster-cold", "raster compiles"); }
    const std::vector<StartPhase> got = StartPhases::Snapshot();
    ASSERT_EQ(got.size(), 1u);
    EXPECT_EQ(got[0].count, 2);
    EXPECT_EQ(got[0].detail, "2 raster compiles");
    EXPECT_GE(got[0].ms, 0.0);
    StartPhases::Clear();
}
#endif
