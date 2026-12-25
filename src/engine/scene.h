#ifndef SCENE_H
#define SCENE_H
#include "farshadow.h"

#include "object.h"
#include "textobject.h"
#include "gameobject.h"
#include "camera.h"
#include "frustum.h"
#include "terrainlayers.h"

#include <raylib.h>
#include "rlgl.h"
#include "raymath.h"
#include "rlights.h"
#include "locallights.h"

#include <string>
#include <vector>
#include <memory>
#include <fstream>
#include <sstream>
#include <random>
#include <array>
#include <unordered_map>

// (#1089) The terrain tool's dig / fill sphere for this frame: the terrain shader draws where it cuts the ground (a line on
// the real surface, a faint tint inside). Body-local, so a render-origin shift between the tool's update and the draw is
// harmless; body = nullptr: none. Set by TerrainTool_Update, read by Scene when it binds the lighting shader.
class Planetoid;
struct ToolSphereHint { const Planetoid* body = nullptr; Vector3 local{ 0, 0, 0 }; float radius = 0.0f; Color color{ 0, 0, 0, 0 }; double time = 0.0; }; // time: when set (stale after 0.1 s: modes without the tool)
inline ToolSphereHint gToolSphere;
#include <functional>

// A shader loaded from a vs/fs pair that reloads itself when either file changes on disk.
// A failed compile keeps the previous working shader.
struct HotShader {
    std::string vsPath, fsPath;
    Shader shader{};
    long vsTime = 0, fsTime = 0;
    double lastCheck = -1e9;     // reloadIfChanged looks at the files at most twice a second
    std::vector<std::string> includes; // files pulled in by `#include "..."` (watched with the fs)

    // Returns true when a new shader was swapped in (callers must re-apply locations/uniforms).
    bool reloadIfChanged(bool force = false);
    void unload();
};

extern bool benchMode; // true in --bench runs: no input-driven camera, scripted tests
// (#4881) Shadow quality: 0 Low, 1 Medium, 2 High (the default, and what every older save reads as). Low skips the wide terrain
// cascade (its pass and its sampling); Medium is High until the per-map sizes follow. Clamped; RAYLIBGAME_SHADOW_QUALITY=N overrides the setting.
void Scene_SetShadowQuality(int quality);
int Scene_ShadowQuality();
bool Scene_WideShadowsWanted(int quality); // the wide cascade runs at this quality
// (#4881) "Minimal", below Low (settings.shadowQuality -1, #5604): no sun shadow maps at all; the shaders gate the sun by the sky terms
// instead (shadow.glsl sunGate). RAYLIBGAME_SHADOWS_MINIMAL=1 starts in it.
// Known limits, accepted for this lowest level (board #6811): a low sun under an open-sided roof reads as plain shade (the
// flags look straight up, where High's maps light the blocks); paler streaks near the top of a dug shaft's walls (a guess:
// the 2 m depth rule is interpolated between vertices, so part of a wall triangle still takes sun).
void Scene_SetShadowsMinimal(bool on);
bool Scene_ShadowsMinimal();
float Scene_SunShutAt(Vector3 renderPos); // Minimal, while a scene draws: how roofed or buried the point is (0 open .. 1); else 0
void SetShadowCompare(unsigned int depthTexture, bool on); // shadow maps: hardware compare on/off (debug previews read raw depth)
// (#4845) The sun's shader colour: k (0..255, after cloud) times the tint, blue 6/255 up, in float (not stepped by a Color).
Vector3 Scene_SunColour(float k, Vector3 tint);

// One shadow cascade's clip planes and depth range from its light distance in metres (#4840): the
// light camera sits `distance` back along the sun, the ortho box spans twice that, and the depth
// range is the far plane minus one (the near plane's value in clip space).
struct CascadeClip { float distance; float clipNear; float clipFar; float depthRange; };
inline CascadeClip CascadeClipFor(float distance) { return { distance, 1.0f, distance * 2.0f, distance * 2.0f - 1.0f }; }

// (#4840) The shadow box's vec2 uniforms (shadow.glsl), x near and y far cascade, as the terrain and the foliage shaders
// both get them. Data, so a unit test holds type and count against the GLSL: a wrong one is only a GL error at run time
// (the value stays 0 and the sun shadows are gone), which the null GL in CI cannot see.
struct ShadowVecUniform { const char* name; float value[2]; int type; int count; };
inline std::array<ShadowVecUniform, 2> ShadowBoxUniforms(float nearHalfExtent, float farHalfExtent, float nearDistance, float farDistance, int mapSize) {
    return { { { "shadowTexel", { 2.0f * nearHalfExtent / mapSize, 2.0f * farHalfExtent / mapSize }, SHADER_UNIFORM_VEC2, 1 },
               { "shadowDepthRange", { CascadeClipFor(nearDistance).depthRange, CascadeClipFor(farDistance).depthRange }, SHADER_UNIFORM_VEC2, 1 } } };
}
// render/foliage-shadows: the shaders bound as foliage (grass, trees, parts, water) read "shadows off"; the terrain keeps them.
inline bool gFoliageSunShadowsOff = false;

class Scene {
    public:
        std::string name; // Name of the scene
        Model skybox{};
        bool isActive; // Current game state
        std::vector<std::unique_ptr<Object>> objects; // Array of objects in the scene
        std::vector<std::unique_ptr<Object>> uiObjects; // Array of UI objects in the scene
        Camera3D camera{}; // Camera for the scene

        std::vector<Light> lights; // Array of lights in the scene
        Vector3 sunColour{ 1, 1, 1 }; // (#4845) slot 0's colour (sun or moon) as the shaders get it; lights[0].color is not used for it
        std::vector<LocalLight> localLights; // lamps, campfires, glowing machines, render space: filled by the game each frame (#139)
        HotShader lighting{ "resources/lighting.vs", "resources/lighting.fs" };
        HotShader depth{ "resources/depth.vs", "resources/depth.fs" };
        HotShader water{ "resources/water.vs", "resources/water.fs" };
        // The height surface of near simulated water (#3451, waterhf.h): its own vertex stage, water.fs unchanged. Loaded
        // only with Fluid::SurfaceDrawOn() (off by default); it gets every uniform `water` gets.
        HotShader waterSurface{ "resources/water_surface.vs", "resources/water.fs" };
        HotShader grass{ "resources/grass.vs", "resources/grass.fs" };
        HotShader trees{ "resources/trees.vs", "resources/trees.fs" };
        HotShader treeDepth{ "resources/trees.vs", "resources/tree_depth.fs" }; // trees and bushes in the shadow pass (fading with distance, #541)
        HotShader farSphere{ "resources/farsphere.vs", "resources/farsphere.fs" };
        HotShader parts{ "resources/parts.vs", "resources/parts.fs" };
        HotShader atmosphereShader{ "resources/skybox.vs", "resources/atmosphere.fs" };
        HotShader skyHalfShader{ "resources/skybox.vs", "resources/skyhalf.fs" }; // (#4884) loaded only with RAYLIBGAME_SKY_HALF
        Material waterMaterial{};
        Model atmosphereDome{};       // a cube like the skybox, drawn over it with the atmosphere shader

        // Atmosphere of the planet the camera is near (set by the game each frame). Tints the sky over
        // the star skybox by sun angle and altitude, and drives day/night haze (fog) and sky ambient.
        struct Atmosphere {
            bool enabled = false;
            Vector3 centre = { 0, 0, 0 }; // render space
            float radius = 0.0f;          // sea level
            float height = 25000.0f;      // fades out from sea level to this altitude
            float hazeHeight = 8000.0f;   // haze (fog) lies in this layer: looking up through it, distant bodies stay clear
            float hazeViewScale = 1.0f;    // (#3713) aerial-perspective view-distance scale: >1 reads the haze thicker from altitude; 1 = today
            Vector3 toLocalX = { 1, 0, 0 }, toLocalY = { 0, 1, 0 }, toLocalZ = { 0, 0, 1 }; // planet-local images of the world axes (clouds)
            float cloudHeight = 1500.0f;  // the cloud layer, above sea level (m)
        } atmosphere;

        Material terrainMaterial{};   // lighting shader + albedo/normal/rough-ao maps + shadow map
        TextureArray terrainLayers{};     // dirt/sand/gravel/grass/snow/ice/stone layers (planet palette)
        Material depthMaterial{};     // depth shader only
        RenderTexture2D shadowMap{};  // depth-only FBO; shadowMap.depth is the sampled texture
        RenderTexture2D shadowNear{}; // the near cascade (sharp shadows close by)
        // #138: a wide terrain-only cascade (+-2 km, ~2 m texels) past the far one, so mountains shadow valleys at dawn and
        // dusk. Read by the terrain shader only (lighting.fs, material slot EMISSION). RAYLIBGAME_WIDE_SHADOWS=0: off.
        RenderTexture2D shadowWide{};
        Matrix lightSpaceWide{};
        float shadowWideHalfExtent = 2000.0f;
        float shadowWideDistance = 4000.0f; // the light camera back along the sun (depth range twice this)
        bool wideShadows = true;
        int wideEvery = 1;          // render it every Nth frame (#1163: at 4 the stale map made shadows jump on and off every 4 frames in flight; RAYLIBGAME_WIDE_EVERY=N)
        int wideFrame = 0;
        FarShadowPose widePose;     // where it was drawn, in the ground's frame (a reused map follows the spin and the origin)
        Matrix wideProj{};
        // (#4881) RAYLIBGAME_FAR_SHADOW_SPREAD=1, shadow quality below High: the far map is kept and redrawn over several
        // frames into farBack, then swapped with farKept; shadowMap is farKept copied, plus the art models and vehicle
        // bodies (farshadow.h).
        bool farSpread = false;
        RenderTexture2D farBack{}, farKept{};
        FarShadowSched farSched;
        Matrix farProj{};
        // (#4881) The bench log's proof that the switch ran: shadow-pass frames, complete far maps drawn and frames with
        // moving casters (art models, vehicle bodies) drawn over the kept map since the reset.
        long farShadowFrames = 0, farShadowRedraws = 0, farShadowMovers = 0;
        void resetFarShadowCount() { farShadowFrames = farShadowRedraws = farShadowMovers = 0; }
        std::string farShadowLine() const {
            const bool on = farSpread && farBack.id > 0 && Scene_ShadowQuality() < 2 && !Scene_ShadowsMinimal();
            return TextFormat("far shadow (#4881): shadow_quality=%d switch=%s frames=%ld redraws=%ld movers=%ld",
                              Scene_ShadowQuality(), on ? "on" : "off", farShadowFrames, farShadowRedraws, farShadowMovers);
        }
        Matrix lightSpaceNear = MatrixIdentity();
        float shadowNearHalfExtent = 32.0f; // half-width of the near cascade's box (2048 texels: ~3 cm)
        Matrix lightSpaceMatrix = MatrixIdentity();
        // Tests: a world point whose sub-texel drift across the shadow map is summed (shadows crawling).
        std::function<DVec3()> shadowProbe;
        float shadowProbeSlide = 0.0f;
        Vector2 shadowProbeLast{};
        bool shadowProbeHave = false;

        // Sun: direction *towards* the light, and shadow-volume parameters.
        Vector3 sunDirection = { 1.0f, 0.0f, 0.0f };
        float shadowHalfExtent = 200.0f;   // half-width of the orthographic shadow box
        float sunDistance = 500.0f;
        float shadowFarDistance = 2000.0f;
        Vector3 shadowSunLocal{ 0, 1, 0 }; uint64_t shadowSunBody = 0; // the stepped shadow light direction (ground frame)

        bool debugDraw = false;  // F3: light marker, shadow box, shadow-map preview
        bool cameraInputEnabled = true;  // false while the debug UI owns the mouse
        float texScale = 0.05f;          // terrain texture repeats per world unit
        Vector3 ambientColor = { 1.0f / 255.0f, 1.0f / 255.0f, 1.0f / 255.0f }; // linear; night side near-black (use the headlamp)
        void reloadShaders();            // force reload (debug UI button)
        int lastDrawCalls = 0;
        int materialPalette = 0;         // lighting.fs: 0 = space materials, 1 = fantasy
        bool drawSkybox = true;          // false: the game clears to a sky colour instead
        Color clearColor = BLACK;        // the scene target's clear (scenetarget.h; --crack-check: magenta)
        Vector3 fogColor = { 0, 0, 0 };  // linear-space fog colour (fantasy: sky haze)
        float fogDensity = 0.0f;         // 0 = no fog
        float weatherCloud = 0.0f;       // weather (set by the game each frame): cloud cover 0..1 greys the sky, dims the sun
        float weatherFog = 0.0f;         // ground fog 0..1 (thick at 1: ~60 m visibility)
        float lightning = 0.0f;          // (#1162) a lightning flash now, 0..1 (set by the game): lights the sky and clouds
        Vector3 lightningDir = { 0, 1, 0 }; //   toward lightningDir (world, unit) and lifts the open-sky ambient briefly
        Vector3 cloudDrift = { 0, 0, 0 }; // weather: how far the wind has carried the clouds (planet-local m)
        std::function<void()> onDrawOpaque3D; // (#4839) opaque world drawing + its flushes, run before the SSR copy and the water pass
        std::function<void()> onDraw3D;  // extra world-space drawing at the end of the main pass
        // (#2581) After the translucent flush, same lighting: what writes no depth and must not be painted over by glass
        // in front of it (particles).
        std::function<void()> onDraw3DLate;
        // (#2454) Art models for this frame (ArtDraw_Submit), before the shadow pass: they cast shadows and draw after onDraw3D.
        std::function<void()> onSubmitModels;
        std::function<void(Shader&)> frameLighting;  // set during onDraw3D: binds shadow cascades + headlamp to a shader
        int opaqueDrawn = 0;             // (#4839) test hook: opaque creatures drawn so far this frame (Animals_Draw3D adds)
        int opaqueDrawnBeforeWater = 0;  //   the value where the SSR copy and the water pass begin: 0 if they were drawn after
        Vector3 frameSun{ 0, 1, 0 }, frameAmbient{}, frameFog{}, frameAmbientUp{}; /* frameAmbientUp: hemisphere ambient up, #130 */ float frameFogDensity = 0.0f;
        Vector3 sunFade{ 0, 0, 0 };            // 1 - the sun light's colour this frame (#276: warm and dim when low), for shadow.glsl's sunTint()
        Vector3 lightDirection{ 1, 0, 0 };     // the directional light this frame: the sun, or the moon at night (#224); the sky keeps sunDirection
        float sunEclipse = 1.0f; // the share of the star's disc a moon leaves uncovered at the camera (1 = all; #1273, RAYLIBGAME_STAR=1)
        float moonLight = 0.0f, moonPhase = 0.0f; // the moon's share as the light (0..1) and its lit fraction (#224)
        Vector4 frameFogShell{};
        std::function<void(Shader&)> frameSkyHaze; // (#4844) sets skyphys_haze.glsl's uniforms for this frame's haze
        // (#2140) The main view's frustum (render space) while onDraw3D runs, so its paths (animals, machine details, crops,
        // avatars, flares, waterfalls, particles) skip what is out of view. True outside onDraw3D, with frustum culling off
        // (the F-key debug toggle), and for the shadow passes, which never call it.
        bool inView(Vector3 centre, float radius) const { return !frameFrustumOn || !frustumCullingEnabled || frameFrustum.sphereVisible(centre, radius); }
        Frustum frameFrustum{};
        bool frameFrustumOn = false;
        // Extra geometry in the depth passes (rings, ring.h): range and draw in the far pass, draw in
        // the mid and near passes (rebuild = the first of the frame).
        std::function<bool(double& dmin, double& dmax)> farExtraRange;
        std::function<void(const RenderContext&)> drawFarExtra;
        std::function<void(const RenderContext&, bool rebuild)> drawPassExtra;

        // Floating origin: render-space (float) = world (double) - renderOrigin. The camera is kept
        // near the render-space origin so vertex positions stay precise anywhere in the system.
        DVec3 renderOrigin{};
        float originRebaseDistance = 1024.0f;
        void syncRenderPositions();               // position = worldPos - renderOrigin for top-level objects
        void updateFloatingOrigin();              // re-centre on the camera when it strays too far
        void setCameraWorld(DVec3 position, DVec3 target);
        DVec3 cameraWorld() const { return renderOrigin + camera.position; }

        Object rootObject;

        Scene(std::string name, bool isActive = false);
        // (#3560) For unit tests: the members' own initializers only, no shaders, meshes or GL. Never destroy such a
        // Scene: ~Scene unloads GPU objects.
        struct NoGpu {};
        explicit Scene(NoGpu) : isActive(false), rootObject("root", "root", {}, {}, WHITE, 1.0f) {}
        virtual ~Scene();
        // Loads the planetoid textures (only the world scene needs them).
        void loadTerrainTextures();
        void drawScene(int gamestate);
        void drawUI(int gamestate);

    private:
        void applyLightingShader();   // (re)binds material + static uniforms after a (re)load
        int locTerrainLayers = -1, locSunOccluder = -1;
        int locViewPos = -1, locLightSpace = -1, locAmbient = -1, locShadowRes = -1, locTexScale = -1, locPalette = -1, locFogColor = -1, locFogDensity = -1, locFogShell = -1, locChunkOrigin = -1, locChunkClip = -1;
        bool terrainTexturesLoaded = false;
};

// Re-centres render space on `centre` for the scope's lifetime (#314, multiplayer): simulation code inside it (player physics)
// sees render-space floats relative to its own player, so it is precise and independent of where the camera and the client's
// floating origin are; a server runs each player in its own scope. The camera moves along; the origin is restored after.
class RenderOriginScope {
public:
    RenderOriginScope(Scene& scene, const DVec3& centre);
    ~RenderOriginScope();
    RenderOriginScope(const RenderOriginScope&) = delete;
    RenderOriginScope& operator=(const RenderOriginScope&) = delete;
private:
    Scene& scene;
    DVec3 saved;
};

#endif
