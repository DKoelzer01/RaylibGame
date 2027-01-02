#include "viewmodel.h"
#include "animcurves.h"
#include "animals.h"
#include "artdraw.h"
#include "artregistry.h"
#include "buildtool.h"
#include "gameui.h"
#include "hotbar.h"
#include "inventory.h"
#include "menus.h"
#include "ranged.h"
#include "navigation.h"
#include "player.h"
#include "rocket.h"
#include "survival.h"
#include "telescope.h"
#include "terraintool.h"
#include "tools.h"
#include "composed.h"
#include "foci.h"
#include "focusbooks.h"
#include "itemdata.h"
#include "magic.h"
#include "melee.h"
#include "toolwear.h"
#include "world.h"
#include "worldtypes.h"
#include "locallights.h"
#include "rlights.h"

#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

extern "C" { typedef void (*PfnClearVm)(unsigned int); extern PfnClearVm glad_glClear; }

namespace {
    // Bob: phase advances half a turn every 1.8 m walked (it was 0.75 m: two to three times too
    // busy in play); the hand traces a figure eight.
    constexpr float kStep = 1.8f;
    constexpr float kBobUp = 0.015f, kBobSide = 0.010f;
    float phase = 0.0f;
    anim::Spring ampSpring(9.0f, 1.0f, 0.0f); // critically damped bob amplitude (omega 9 rad/s: ~0.5 s settle)
    float amp = 0.0f;                          // current bob amplitude, from ampSpring
    Vector3 bob{ 0, 0, 0 };
    // Swing (a mining stroke or a chop) and dip (switching what is held), 0..1 progress.
    int seenSwings = 0;
    float swing = 1.0f, dip = 1.0f;
    anim::Spring loweredSpring(12.0f, 1.0f, 0.0f); // critically damped lowering (omega 12 rad/s: ~0.4 s settle)
    float lowered = 0.0f;                           // current lowered amount, from loweredSpring
    bool meleeOn = false; float mPitch = 0.0f, mYaw = 0.0f, mSide = 0.0f; bool mBack = false; // (#1216) the melee swing's pose (degrees, m)
    std::string held;           // what the hand holds: "" hands, a tool id, or an item id (a cube)
    bool visible = false;
    bool focusArtDrawn = false; // (#2780) the last frame drew a focus by its art model

    // The foci table is never asked while magic is off (as Focus_CastsRmb).
    bool IsFocus(const std::string& id) { return !id.empty() && Magic_Enabled() && Foci_Find(id) >= 0; }

    std::string Held() {
        if (buildTool.active) {
            const std::string& s = Hotbar_Slot(Hotbar_Selected());
            return s == kHotbarTerrainTool || inventory.held(s) <= 0 ? std::string() : s; // only what is carried (#272; #1503: held counts a composed copy)
        }
        if (Hotbar_Selected() >= 0) { // a torch in hand (#558: it showed an empty glove, selecting it clears heldTool)
            const std::string& s = Hotbar_Slot(Hotbar_Selected());
            if (Hotbar_IsLight(s) && inventory.held(s) > 0) return s;
            if (Ranged_RmbAims(s) && inventory.held(s) > 0) return s; // (#2656) a bow, sling, throwing stone: an empty glove before
            if (IsFocus(s) && inventory.held(s) > 0) return s;        // (#2780) a wand, staff or scepter: the hotbar cell casts
        }
        return inventory.held(terrainTool.heldTool) > 0 ? terrainTool.heldTool : std::string(); // (#1503) count() ignores a composed copy: it drew an empty glove
    }

    // The held torch's flame (#558): a few additive sprites in the hands' own view space, rising from the head.
    struct Flame { Vector3 p, v; float age, life, size; };
    std::vector<Flame> flames;
    float flameSpawn = 0.0f;
    bool IsTorch(const std::string& id) { return id == "torch" || id == "fibre_torch"; }

    Color Scale(Color c, float k) {
        return { (unsigned char)std::clamp((int)(c.r * k), 0, 255), (unsigned char)std::clamp((int)(c.g * k), 0, 255), (unsigned char)std::clamp((int)(c.b * k), 0, 255), 255 };
    }

    // A box of `size` centred at the origin of `m`, its faces shaded by a light from above left.
    void Box(const Matrix& m, Vector3 size, Color col, float light) {
        const Vector3 h = Vector3Scale(size, 0.5f);
        Vector3 v[8];
        for (int i = 0; i < 8; ++i) v[i] = Vector3Transform({ (i & 1) ? h.x : -h.x, (i & 2) ? h.y : -h.y, (i & 4) ? h.z : -h.z }, m);
        static const int faces[6][4] = { { 0, 4, 6, 2 }, { 1, 3, 7, 5 }, { 0, 1, 5, 4 }, { 2, 6, 7, 3 }, { 0, 2, 3, 1 }, { 4, 5, 7, 6 } }; // counter-clockwise from outside (#273: they were inside out)
        static const Vector3 normals[6] = { { -1, 0, 0 }, { 1, 0, 0 }, { 0, -1, 0 }, { 0, 1, 0 }, { 0, 0, -1 }, { 0, 0, 1 } };
        const Vector3 lightDir = Vector3Normalize({ -0.45f, 0.8f, 0.4f });
        Matrix rot = m; rot.m12 = rot.m13 = rot.m14 = 0.0f;
        rlBegin(RL_QUADS);
        for (int f = 0; f < 6; ++f) {
            const Vector3 n = Vector3Normalize(Vector3Transform(normals[f], rot));
            const float k = light * (0.55f + 0.45f * std::max(0.0f, Vector3DotProduct(n, lightDir)));
            const Color c = Scale(col, k);
            rlColor4ub(c.r, c.g, c.b, 255);
            for (int j = 0; j < 4; ++j) rlVertex3f(v[faces[f][j]].x, v[faces[f][j]].y, v[faces[f][j]].z);
        }
        rlEnd();
    }
    Matrix At(Vector3 p, Vector3 rotDeg = { 0, 0, 0 }) {
        return MatrixMultiply(MatrixRotateXYZ(Vector3Scale(rotDeg, DEG2RAD)), MatrixTranslate(p.x, p.y, p.z));
    }

    Color TierColour(int tier) {
        switch (tier) {
            case 1: return { 135, 128, 120, 255 };
            case 2: return { 180, 180, 186, 255 };
            case 3: return { 120, 126, 140, 255 };
            case 4: return { 205, 180, 215, 255 };
            default: return GRAY;
        }
    }
}

Vector3 Viewmodel_BobOffset() { return bob; }
bool Viewmodel_Visible() { return visible; }
bool Viewmodel_FocusArtDrawn() { return focusArtDrawn; }

ArtTint FocusRunesTint(const art::ArtModel& model, const std::string& focusId, bool inscribed, float light) {
    ArtTint tint;
    const int runes = model.materialIndex("runes");
    if (runes < 0) return tint;
    if (!inscribed) { tint.add(runes, 0.06f, 0.05f, 0.045f); return tint; } // carved grooves, near black (linear)
    // Lit in the item's colour (magic_items.txt: the wand violet, the staff green, the scepter gold). The draw multiplies
    // the base colour by the light, so dividing by it keeps the runes as bright at night as by day (capped: 4x at a 0.25 light).
    const ItemDef* def = itemDB.find(focusId);
    const Color c = def ? def->color : Color{ 200, 200, 255, 255 };
    const float k = 1.0f / std::max(light, 0.25f);
    tint.add(runes, powf(c.r / 255.0f, 2.2f) * k, powf(c.g / 255.0f, 2.2f) * k, powf(c.b / 255.0f, 2.2f) * k); // linear, as the pickaxe head
    return tint;
}

void Viewmodel_Update(Scene& world, float dt) {
    (void)world;
    // Speed along the ground (grounded velocity is relative to the surface).
    const Vector3 flat = Vector3Subtract(player.velocity, Vector3Scale(player.up, Vector3DotProduct(player.velocity, player.up)));
    const float speed = player.grounded && !player.flyMode ? Vector3Length(flat) : 0.0f;
    phase += PI * speed * dt / kStep;
    if (phase > 2.0f * PI * 1000.0f) phase = fmodf(phase, 2.0f * PI);
    const float setting = settings.handBob == 2 ? 0.0f : settings.handBob == 1 ? 0.5f : 1.0f;
    const float target = std::clamp(speed / player.walkSpeed, 0.0f, 1.0f) * setting * (settings.reduceMotion ? 0.5f : 1.0f);
    amp = ampSpring.step(target, dt); // critically damped: smooth start/stop, no overshoot
    bob = { kBobSide * sinf(phase) * amp, -kBobUp * sinf(phase) * sinf(phase) * amp, 0.0f };
    // Swing on each stroke or chop; dip when what is held changes.
    if (terrainTool.swings != seenSwings) { seenSwings = terrainTool.swings; swing = 0.0f; }
    swing = std::min(1.0f, swing + dt / std::max(terrainTool.swingTime, 0.1f)); // one swing per cooldown
    // (#1216) A melee swing in phases: the wind-up cocks the tool back and to the right (further for a heavy), the hit window
    // brings it across and down, the recovery returns it; the chained light swings back the other way. Held still while
    // dt is 0 (the hit-stop).
    if (dt > 0.0f || !Animals_MeleeBusy()) {
        int ph = 0; float f = 0.0f, charge = 0.0f; bool back = false;
        meleeOn = Animals_MeleePose(ph, f, charge, back);
        mPitch = mYaw = mSide = 0.0f; mBack = back;
        if (meleeOn) {
            const float k = 1.0f + 0.4f * charge;
            const float cockP = 40.0f * k, cockY = 35.0f * k, endP = -50.0f, endY = -40.0f;
            if (ph == 1) { const float e = f * f * (3.0f - 2.0f * f); mPitch = cockP * e; mYaw = cockY * e; }
            else if (ph == 2) { mPitch = cockP + (endP - cockP) * f; mYaw = cockY + (endY - cockY) * f; }
            else { const float e = 1.0f - f; mPitch = endP * e; mYaw = endY * e; }
            if (back) mYaw = -mYaw;
            mSide = 0.06f * (mYaw / 40.0f);
        }
    }
    const std::string now = Held();
    if (now != held) { held = now; dip = 0.0f; flames.clear(); }
    dip = std::min(1.0f, dip + dt / 0.25f);
    const float lowerTarget = (GameUI_InventoryOpen() || Nav_MapOpen()) ? 1.0f : 0.0f;
    lowered = loweredSpring.step(lowerTarget, dt); // critically damped: no snap, no overshoot
}

// (#1588) The light the world's own point lights give the hand at the eye: local lights (lamps, torches, campfires, glowing
// machines; shadow.glsl's (1 - d/range)^2 falloff, its wrap ~0.75 for a hand) and the scene's point / spot lights (the
// camera light, the held lamp; lighting.fs's alpha x 3 / (1 + 4 (d/range)^2), a spot at half: the hand sits at its beam's
// edge). By luminance, 0..1. Before, the hand took only the sky, the sun and the headlamp: black in a torch-lit cave
// while the walls around it were bright.
static float LocalLightAtEye(const Scene& world) {
    const Vector3 eye = world.camera.position;
    auto lum = [](float r, float g, float b) { return 0.2126f * r + 0.7152f * g + 0.0722f * b; };
    float sum = 0.0f;
    for (const LocalLight& L : world.localLights) {
        const float d = Vector3Distance(L.position, eye);
        if (d >= L.range || L.range <= 0.0f) continue;
        const float f = 1.0f - d / L.range;
        sum += lum(L.color.x, L.color.y, L.color.z) * L.intensity * f * f * 0.75f;
    }
    for (const Light& L : world.lights) {
        if (!L.enabled || (L.type != LIGHT_POINT && L.type != LIGHT_SPOT)) continue;
        const float range = L.type == LIGHT_POINT ? std::max(L.target.x, 1.0f) : std::max(Vector3Distance(L.target, L.position), 1.0f);
        const float dl = Vector3Distance(L.position, eye) / range;
        const float a = L.color.a / 255.0f * 3.0f / (1.0f + 4.0f * dl * dl) * (L.type == LIGHT_SPOT ? 0.5f : 1.0f);
        sum += lum(L.color.r / 255.0f, L.color.g / 255.0f, L.color.b / 255.0f) * a;
    }
    return std::isfinite(sum) ? std::min(sum, 1.0f) : 0.0f;
}
static float gViewmodelLight = -1.0f; // (#1588) the hand's eased light (Viewmodel_Light)
float Viewmodel_Light() { return gViewmodelLight; }

void Viewmodel_Draw(Scene& world) {
    visible = settings.showHands && !player.flyMode && !Rocket_Boarded() && !telescope.active && !survival.dead;
    if (!visible) return;
    // Light (#203): it came only from the sun's height (0.28 at night at least), so the hands glowed in caves, in the
    // shade and at night. Now: sky light scaled by how buried the eye is (the terrain's own rule), sunlight only when
    // no terrain stands between the eye and the sun (one ray), the headlamp; eased so walking into shade doesn't pop.
    const Vector3 sunDir = Vector3Normalize(world.sunDirection);
    const float sunUp = Vector3DotProduct(sunDir, player.up);
    const float day = std::clamp((sunUp + 0.15f) / 0.4f, 0.0f, 1.0f);
    float sky = 1.0f, sunVis = day > 0.0f ? 1.0f : 0.0f;
    if (Planetoid* b = player.nearest) {
        const Vector3 eye = world.camera.position, l = b->toLocal(eye);
        const float len = Vector3Length(l);
        if (b->field && len > 1.0f) b->field->materialSky(l, 1.0f, 1.0f, Vector3Scale(l, 1.0f / len), sky);
        TerrainHit th;
        if (sunVis > 0.0f && RaycastTerrain(world, Ray{ Vector3Add(eye, Vector3Scale(sunDir, 0.3f)), sunDir }, 120.0f, th)) sunVis = 0.0f;
        // (#898/#1067) In a pit or shaft open straight up, the sky as the terrain there takes it (the depth term alone made
        // the hands black a few metres down while the walls around them were lit).
        if (sky < 0.85f && !RaycastTerrain(world, Ray{ eye, player.up }, 150.0f, th)) sky = 0.85f;
    }
    float target = (0.08f + 0.27f * day) * sky + 0.65f * day * sunVis * sky;
    if (survival.headlamp) target = std::max(target, 0.8f);
    target = std::min(1.0f, target + LocalLightAtEye(world)); // (#1588) lamps, torches, the camera light
    // (#1588) The eased value carries over frames: one non-finite target or frame time made it NaN for good, and every box
    // drew black from then on (a NaN colour clamps to 0). Both are guarded.
    if (!std::isfinite(target)) target = 0.35f;
    float& light = gViewmodelLight;
    const float dtl = GameFrameTime();
    light = light < 0.0f || !std::isfinite(light) || !(dtl > 0.0f) ? target : light + (target - light) * (1.0f - expf(-dtl / 0.15f));
    const float handLight = IsTorch(held) ? std::max(light, 0.55f) : light; // a held torch lights its own hand (#558)

    rlDrawRenderBatchActive();
    if (glad_glClear) glad_glClear(0x00000100); // depth only: the hands draw over the world, never into it
    const double nearDefault = rlGetCullDistanceNear(), farDefault = rlGetCullDistanceFar();
    rlSetClipPlanes(0.01, 10.0);
    Camera3D cam{};
    cam.position = { 0, 0, 0 };
    cam.target = { 0, 0, -1 };
    cam.up = { 0, 1, 0 };
    cam.fovy = 55.0f; // fixed: the hands don't stretch with the FOV setting
    cam.projection = CAMERA_PERSPECTIVE;
    BeginMode3D(cam);
    rlDisableBackfaceCulling();

    // The hand's pose: low right, bobbing, swinging, dipping, lowered while a screen is open.
    const float s = meleeOn ? 0.0f : sinf(PI * swing), d = sinf(PI * dip);
    const Vector3 base = { 0.27f + bob.x + mSide, -0.235f + bob.y - 0.12f * d - 0.3f * lowered, -0.52f - 0.06f * s };
    const Matrix hand = MatrixMultiply(MatrixRotateXYZ({ DEG2RAD * (8.0f - 55.0f * s + mPitch), DEG2RAD * (-12.0f - mYaw), DEG2RAD * 4.0f }), MatrixTranslate(base.x, base.y, base.z));
    auto local = [&](Vector3 p, Vector3 rotDeg = { 0, 0, 0 }) { return MatrixMultiply(At(p, rotDeg), hand); };

    const Color glove = { 176, 186, 198, 255 }, cuff = { 120, 130, 145, 255 };
    Box(local({ 0, 0, 0.11f }), { 0.10f, 0.09f, 0.07f }, cuff, handLight);          // suit cuff
    Box(local({ 0, 0, 0 }), { 0.085f, 0.07f, 0.15f }, glove, handLight);             // glove
    const ToolSpec tool = ToolOf(held);
    // (#2620) A bow, a sling or a throwing stone with its art model (models.txt "item:<id>", tools/ranged_build.py).
    const bool rangedArt = (held == "weapon_bow" || held == "weapon_sling" || held == "throwing_stone") && art::ArtModelFor("item:" + held);
    const art::ModelEntry* focusEntry = nullptr;
    const auto focusArt = !rangedArt && IsFocus(held) ? art::ArtModelFor("item:" + held, &focusEntry) : nullptr;
    focusArtDrawn = false;
    if (focusArt) {
        // (#2780) A wand, staff or scepter in the tool's handle frame (the .glb is built in it, the grip wrap at the fist), its
        // runes lit when the copy is inscribed. The staff's 1.5 m runs off the top and bottom of the view, as a held staff would.
        const Matrix handle = MatrixMultiply(MatrixScale(0.65f, 0.65f, 0.65f), local({ 0, 0.09f, -0.07f }, { -14, 0, 10 }));
        // The selected hotbar cell is the copy that casts (Focus_CastsRmb); ToolWear_HeldData would take any copy with a record.
        const int sel = Hotbar_Selected();
        const InvSlot* cell = sel >= 0 ? &inventory.grid()[Inventory::kGrid + sel] : nullptr;
        const bool inscribed = cell && cell->id == held && Focus_BookId(cell->data) != 0;
        rlDrawRenderBatchActive(); // the hand's boxes first
        focusArtDrawn = ArtDraw_DrawNow(focusArt, MatrixMultiply(focusEntry->placement(), handle), light,
                                        FocusRunesTint(*focusArt, held, inscribed, light)) > 0;
    } else if (rangedArt) {
        // Ranged_Draw (0..1): the bow's string pulled back toward the eye with an arrow on it; the sling whirled up to
        // speed beside the fist. GUESS: the poses and sizes (the bow at 0.55 scale canted 15 degrees, 2.5 sling turns a
        // second at a full wind-up).
        const float draw = std::clamp(Ranged_Draw(), 0.0f, 1.0f);
        const art::ModelEntry* entry = nullptr;
        const auto m = art::ArtModelFor("item:" + held, &entry);
        rlDrawRenderBatchActive(); // the hand's boxes first
        if (held == "weapon_bow") {
            // At rest in the glove, canted; drawn, it swings to the middle of the view (upright, a little canted) so the
            // arrow lies along the line of sight under the crosshair (from the glove the pull reads as a line to the corner).
            const Matrix rest = local({ -0.04f, 0.1f, -0.1f }, { 0, 0, 15 });
            const Vector3 restP = { rest.m12, rest.m13, rest.m14 }, aimP = { 0.05f, -0.09f, -0.62f };
            const Quaternion q = QuaternionSlerp(QuaternionFromMatrix(rest), QuaternionFromMatrix(MatrixRotateZ(-8.0f * DEG2RAD)), draw);
            const Vector3 p = Vector3Lerp(restP, aimP, draw);
            const Matrix bow = MatrixMultiply(MatrixScale(0.55f, 0.55f, 0.55f), MatrixMultiply(QuaternionToMatrix(q), MatrixTranslate(p.x, p.y, p.z)));
            ArtDraw_DrawNow(m, MatrixMultiply(entry->placement(), bow), light);
            // The string, from each nock (the model's (0, +-0.556, 0.114)) to the nock point, a box along each half.
            const Vector3 nock = { 0, 0, 0.12f + 0.4f * draw };
            for (float s : { 1.0f, -1.0f }) {
                const Vector3 a = { 0, s * 0.556f, 0.114f }, d = Vector3Subtract(nock, a);
                const float len = Vector3Length(d);
                const Vector3 y = Vector3Scale(d, 1.0f / len), x = Vector3Normalize(Vector3CrossProduct(y, { 0, 0, 1 })), z = Vector3CrossProduct(x, y);
                const Vector3 c = Vector3Add(a, Vector3Scale(d, 0.5f));
                const Matrix half = { x.x, y.x, z.x, c.x, x.y, y.y, z.y, c.y, x.z, y.z, z.z, c.z, 0, 0, 0, 1 };
                Box(MatrixMultiply(half, bow), { 0.01f, len, 0.01f }, { 226, 214, 176, 255 }, light);
            }
            const art::ModelEntry* ae = nullptr;
            if (draw > 0.01f)
                if (const auto arrow = art::ArtModelFor("proj:arrow", &ae)) { // nocked: its tip forward (-z), past the grip
                    const Matrix on = MatrixMultiply(MatrixRotateX(-90.0f * DEG2RAD), MatrixTranslate(0.025f, 0.0f, nock.z - 0.35f));
                    ArtDraw_DrawNow(arrow, MatrixMultiply(MatrixMultiply(ae->placement(), on), bow), light);
                }
        } else if (held == "weapon_sling") {
            // The cords hang from the fist; aimed, they whirl in a circle beside it, in the view's plane (about the view
            // axis), so the pouch sweeps up past the fist where it shows (hanging down, it is under the screen's edge).
            // At rest it is held up and forward over the fist (-130 degrees) so it is seen at all. (Ranged_Draw is the bow's only.)
            static float spin = 0.0f;
            spin = Ranged_Aiming() ? fmodf(spin + GameFrameTime() * 2.5f * 2.0f * PI, 2.0f * PI) : 0.0f;
            const Matrix sling = MatrixMultiply(MatrixMultiply(MatrixScale(0.5f, 0.5f, 0.5f), MatrixRotateZ(-130.0f * DEG2RAD + spin)), local({ 0, 0.02f, -0.06f }));
            ArtDraw_DrawNow(m, MatrixMultiply(entry->placement(), sling), light);
            const art::ModelEntry* se = nullptr;
            if (const auto stone = art::ArtModelFor("item:throwing_stone", &se)) // in the pouch (its seat at (0, -0.47, 0))
                ArtDraw_DrawNow(stone, MatrixMultiply(MatrixMultiply(se->placement(), MatrixTranslate(0, -0.44f, 0)), sling), light);
        } else { // a throwing stone in the fist
            ArtDraw_DrawNow(m, MatrixMultiply(MatrixMultiply(entry->placement(), MatrixScale(1.2f, 1.2f, 1.2f)), local({ 0, 0.06f, -0.08f }, { 10, 20, 0 })), light);
        }
    } else if (IsTorch(held)) {
        // A thin stick held upright (it was an item cube, #558), a wrapped head, and the particle flame over it.
        const bool fibre = held == "fibre_torch";
        const float lit = std::max(light, 0.55f); // its own flame lights the stick and the glove (they read black at night)
        const Matrix stick = local({ 0, 0.1f, -0.05f }, { -10, 0, 8 });
        Box(stick, { 0.016f, 0.3f, 0.016f }, fibre ? Color{ 150, 135, 80, 255 } : Color{ 120, 84, 50, 255 }, lit);
        const Matrix head = MatrixMultiply(At({ 0, 0.15f, 0 }), stick);
        Box(head, { 0.03f, 0.05f, 0.03f }, fibre ? Color{ 170, 150, 90, 255 } : Color{ 92, 70, 52, 255 }, lit);
        const Vector3 foot = Vector3Transform({ 0, 0.18f, 0 }, stick); // the flame's foot in view space
        const float dt = GameFrameTime();
        flameSpawn += dt * (fibre ? 45.0f : 60.0f);
        while (flameSpawn >= 1.0f && flames.size() < 64) {
            flameSpawn -= 1.0f;
            const float a = GetRandomValue(0, 1000) * 0.001f * 2.0f * PI, r = GetRandomValue(0, 1000) * 0.001f * 0.008f;
            flames.push_back({ { foot.x + cosf(a) * r, foot.y, foot.z + sinf(a) * r },
                               { cosf(a) * 0.01f, 0.1f + GetRandomValue(0, 100) * 0.0006f, sinf(a) * 0.01f },
                               0.0f, 0.22f + GetRandomValue(0, 100) * 0.0015f, (fibre ? 0.026f : 0.032f) * (0.8f + GetRandomValue(0, 100) * 0.004f) });
        }
        if (flameSpawn > 1.0f) flameSpawn = 1.0f;
        for (Flame& f : flames) { f.age += dt; f.p = Vector3Add(f.p, Vector3Scale(f.v, dt)); f.v.y += 0.15f * dt; }
        flames.erase(std::remove_if(flames.begin(), flames.end(), [](const Flame& f) { return f.age >= f.life; }), flames.end());
        rlDrawRenderBatchActive();
        rlSetBlendMode(BLEND_ADDITIVE);
        rlDisableDepthMask();
        rlBegin(RL_TRIANGLES); // each sprite a soft disc: its colour at the centre, black (nothing, additive) at the rim
        for (const Flame& f : flames) {
            const float k = f.age / f.life;                                    // 0 new .. 1 gone
            const float sz = f.size * (1.0f - 0.7f * k);                       // shrinks as it rises
            const float fade = (1.0f - k) * std::min(1.0f, f.age * 25.0f);
            const unsigned char r = (unsigned char)(255 * fade), g = (unsigned char)((220 - 150 * k) * fade), b = (unsigned char)((120 - 110 * k) * fade); // yellow -> deep orange
            constexpr int kSeg = 8;
            for (int j = 0; j < kSeg; ++j) {
                const float a0 = 2.0f * PI * j / kSeg, a1 = 2.0f * PI * (j + 1) / kSeg;
                rlColor4ub(r, g, b, 255); rlVertex3f(f.p.x, f.p.y, f.p.z);
                rlColor4ub(0, 0, 0, 255);
                rlVertex3f(f.p.x + cosf(a0) * sz, f.p.y + sinf(a0) * sz * 1.4f, f.p.z); // a little taller than wide
                rlVertex3f(f.p.x + cosf(a1) * sz, f.p.y + sinf(a1) * sz * 1.4f, f.p.z);
            }
        }
        rlEnd();
        rlDrawRenderBatchActive();
        rlEnableDepthMask();
        rlSetBlendMode(BLEND_ALPHA);
    } else if (!held.empty() && held.rfind("weapon_", 0) == 0) {
        // (#1219) A composed weapon: a short grip in the fist, its head in the head material's colour (the held copy's record).
        const Color wood = { 120, 84, 50, 255 };
        Color head = { 170, 170, 175, 255 };
        if (const PartMaterial* m = Composed_Material(ItemData::Get(ToolWear_HeldData(held), "h"))) head = { m->r, m->g, m->b, 255 };
        const WeaponClass wc = Weapon_ClassOf(held);
        const Matrix grip = MatrixMultiply(MatrixScale(0.65f, 0.65f, 0.65f), local({ 0, 0.09f, -0.07f }, { -14, 0, 10 }));
        auto onGrip = [&](Vector3 p, Vector3 rotDeg = { 0, 0, 0 }) { return MatrixMultiply(At(p, rotDeg), grip); };
        // (#1587, playtest: "you slap enemies with the back of a sword") The swing is mostly a pitch (40 deg back to 50 down) with
        // some yaw across: an upright blade facing the view swept its flat forward. Turned about its length so the edge leads
        // the chop. (#1587 FAIL, "diagonal compared to the swing direction") 70 deg left it 20 deg off at impact, and the swing's
        // yaw (+35 to -40 deg) spins a near-upright blade about its length, so the edge faced the motion only for an instant:
        // Now measured from the swing itself: the blade tip's motion through the middle of the hit window (the pose below, as
        // the hand's), in the grip's own frame, gives the turn about the blade's length that puts the edge along it. A forward
        // swing and a chained back one sweep different diagonals: each has its own (held for the whole swing, no twisting).
        auto edgeTurnFor = [&](bool backSwing) {
            const float cockP = 40.0f, cockY = 35.0f, endP = -50.0f, endY = -40.0f, sgn = backSwing ? -1.0f : 1.0f;
            auto gripAt = [&](float f) {
                const float p = cockP + (endP - cockP) * f, y = sgn * (cockY + (endY - cockY) * f), side = 0.06f * (y / 40.0f);
                const Matrix h = MatrixMultiply(MatrixRotateXYZ({ DEG2RAD * (8.0f + p), DEG2RAD * (-12.0f - y), DEG2RAD * 4.0f }), MatrixTranslate(0.27f + side, -0.235f, -0.52f));
                return MatrixMultiply(MatrixScale(0.65f, 0.65f, 0.65f), MatrixMultiply(At({ 0, 0.09f, -0.07f }, { -14, 0, 10 }), h));
            };
            const Matrix g0 = gripAt(0.5f), g1 = gripAt(0.52f);
            const Vector3 tip = { 0, 0.4f, 0 };
            const Vector3 d = Vector3Subtract(Vector3Transform(tip, g1), Vector3Transform(tip, g0)); // view space
            const Matrix inv = MatrixInvert(g0);
            const Vector3 dl = Vector3Subtract(Vector3Transform(d, inv), Vector3Transform({ 0, 0, 0 }, inv)); // the grip's frame
            return RAD2DEG * atan2f(-dl.z, dl.x); // At's Y turn that lays the blade's local X (its edge) along it
        };
        static const float kEdgeFwd = edgeTurnFor(false), kEdgeBack = edgeTurnFor(true);
        const float kEdgeTurn = mBack ? kEdgeBack : kEdgeFwd;
        switch (wc) {
            case WeaponClass::Spear:
                Box(onGrip({ 0, 0.12f, 0 }), { 0.024f, 0.62f, 0.024f }, wood, light);
                Box(onGrip({ 0, 0.47f, 0 }, { 0, kEdgeTurn, 0 }), { 0.05f, 0.12f, 0.012f }, head, light); // (#1587) its edge leads
                break;
            case WeaponClass::Mace:
                Box(onGrip({ 0, 0, 0 }), { 0.03f, 0.36f, 0.03f }, wood, light);
                Box(onGrip({ 0, 0.2f, 0 }, { 0, 45, 0 }), { 0.09f, 0.09f, 0.09f }, head, light);
                break;
            default: { // knife, sword, greatsword: a guard and a blade
                const float len = wc == WeaponClass::Knife ? 0.16f : wc == WeaponClass::TwoHanded ? 0.62f : 0.46f;
                const float w = wc == WeaponClass::TwoHanded ? 0.06f : 0.045f;
                Box(onGrip({ 0, -0.04f, 0 }), { 0.03f, 0.12f, 0.03f }, wood, light);
                Box(onGrip({ 0, 0.025f, 0 }, { 0, kEdgeTurn, 0 }), { wc == WeaponClass::Knife ? 0.06f : 0.13f, 0.02f, 0.03f }, Color{ (unsigned char)(head.r * 0.7f), (unsigned char)(head.g * 0.7f), (unsigned char)(head.b * 0.7f), 255 }, light);
                Box(onGrip({ 0, 0.035f + len * 0.5f, 0 }, { 0, kEdgeTurn, 0 }), { w, len, 0.012f }, head, light); // (#1587) its edge leads
                break;
            }
        }
    } else if (held.empty() || tool.type == ToolType::Hands) {
        if (held.empty()) {
            Box(local({ 0, 0.005f, -0.1f }, { -12, 0, 0 }), { 0.08f, 0.03f, 0.07f }, glove, light); // open fingers
            Box(local({ -0.05f, 0.01f, -0.03f }, { 0, 0, 30 }), { 0.025f, 0.025f, 0.06f }, glove, light); // thumb
        } else {
            // An item: a small cube of its colour in the hand.
            const ItemDef* def = itemDB.find(held);
            Color col = def ? def->color : GRAY;
            float lit = light;
            // A hot (or radioactive) stack glows (#580): its colour pulled toward the glow, lit by itself.
            const int sel = Hotbar_Selected();
            if (sel >= 0) {
                const InvSlot& cell = inventory.grid()[Inventory::kGrid + sel];
                if (cell.id == held) {
                    const ItemGlow g = Item_Glow(cell);
                    if (g.strength > 0.0f) {
                        const float k = g.strength;
                        col = { (unsigned char)(col.r + (g.color.r - col.r) * k), (unsigned char)(col.g + (g.color.g - col.g) * k), (unsigned char)(col.b + (g.color.b - col.b) * k), 255 };
                        lit = std::max(light, 0.35f + 0.65f * k);
                    }
                }
            }
            Box(local({ 0, 0.07f, -0.08f }, { 10, 20, 0 }), { 0.11f, 0.11f, 0.11f }, col, lit);
        }
    } else {
        // A tool: a wooden handle rising nearly upright out of the fist (leaning a little forward and
        // in), its head across the top. It leaned 52 degrees forward and read as lying along the view.
        const Color wood = { 120, 84, 50, 255 };
        Color head = TierColour(tool.tier);
        // (#1449) A composed tool's head in its own head material's colour (the held copy's record), as weapons do.
        if (const PartMaterial* m = Composed_Material(ItemData::Get(ToolWear_HeldData(held), "h"))) head = { m->r, m->g, m->b, 255 };
        // Scaled to 0.65: full size, the head filled the upper right of the view.
        const Matrix handle = MatrixMultiply(MatrixScale(0.65f, 0.65f, 0.65f), local({ 0, 0.09f, -0.07f }, { -14, 0, 10 }));
        // (#2452) A tool with an art model (models.txt "item:<tool>") draws it in the handle's frame (the .glb is built
        // in it: origin at the handle's centre, the handle along +y), its "head" material tinted the head's colour.
        // (#2672 batch G) Every tool type: "item:pickaxe", "item:axe", "item:shovel", "item:hoe" (tools/handtools_build.py).
        {
            const art::ModelEntry* entry = nullptr;
            if (const auto m = art::ArtModelFor(std::string("item:") + ToolTypeName(tool.type), &entry)) {
                ArtTint tint;
                tint.material = m->materialIndex("head");
                const unsigned char c[3] = { head.r, head.g, head.b };
                for (int k = 0; k < 3; ++k) tint.rgb[k] = powf(c[k] / 255.0f, 2.2f); // the base colour factor is linear
                rlDrawRenderBatchActive(); // the boxes drawn so far (the hand) go first
                ArtDraw_DrawNow(m, MatrixMultiply(entry->placement(), handle), light, tint);
                rlDrawRenderBatchActive();
                rlEnableBackfaceCulling();
                EndMode3D();
                rlSetClipPlanes(nearDefault, farDefault);
                return;
            }
        }
        Box(handle, { 0.028f, 0.42f, 0.028f }, wood, light);
        auto onHandle = [&](Vector3 p, Vector3 rotDeg = { 0, 0, 0 }) { return MatrixMultiply(At(p, rotDeg), handle); };
        switch (tool.type) {
            case ToolType::Pickaxe:
                Box(onHandle({ 0, 0.2f, 0 }), { 0.045f, 0.04f, 0.32f }, head, light); // the head runs along the view (#273)
                Box(onHandle({ 0, 0.18f, 0.17f }, { 25, 0, 0 }), { 0.035f, 0.03f, 0.06f }, head, light);
                Box(onHandle({ 0, 0.18f, -0.17f }, { -25, 0, 0 }), { 0.035f, 0.03f, 0.06f }, head, light);
                break;
            case ToolType::Axe:
                Box(onHandle({ 0, 0.17f, -0.06f }), { 0.02f, 0.1f, 0.12f }, head, light); // the blade points away (#273)
                break;
            case ToolType::Shovel:
                Box(onHandle({ 0, 0.27f, 0 }), { 0.15f, 0.17f, 0.018f }, head, light);
                break;
            case ToolType::Hoe: // a flat blade at right angles to the top of the handle
                Box(onHandle({ 0, 0.2f, -0.06f }), { 0.14f, 0.025f, 0.12f }, head, light); // the blade reaches away from you (#273)
                break;
            default: break;
        }
    }

    rlDrawRenderBatchActive(); // the quads are batched: draw them before culling comes back on (#273)
    rlEnableBackfaceCulling();
    EndMode3D();
    rlSetClipPlanes(nearDefault, farDefault);
}
