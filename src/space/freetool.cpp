// (#3289 P8) The build tool's free-object mode (freetool.h).
#include "freetool.h"
#include "audio.h"
#include "buildtool.h"
#include "freecatalog.h"
#include "freegeom.h"
#include "gameui.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "terraintool.h"
#include "uipalette.h"
#include "world.h"

#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <cmath>

FreeToolNetEdit gFreeToolNetEdit;

namespace {
constexpr int kSnapUnits = 16;        // 0.125 m in FreeObj's 1/128 m units
constexpr float kGroundPlotReach = 6.0f; // m: the ground takes a free object only this near a plot (the plot holds it)
constexpr int kYawStep = 15, kYawFine = 1; // degrees

FreeToolAim aim;
Plot* pickPlot = nullptr; // the free object LMB is on (the break code's aim)
uint32_t pickId = 0;

void QMul(const float a[4], const float b[4], float out[4]) { // a * b: b turns first
    out[0] = a[3] * b[0] + a[0] * b[3] + a[1] * b[2] - a[2] * b[1];
    out[1] = a[3] * b[1] - a[0] * b[2] + a[1] * b[3] + a[2] * b[0];
    out[2] = a[3] * b[2] + a[0] * b[1] - a[1] * b[0] + a[2] * b[3];
    out[3] = a[3] * b[3] - a[0] * b[0] - a[1] * b[1] - a[2] * b[2];
}

// The object's rotation: the yaw about its own up, then its up turned onto n (a plot axis; +y: upright).
void Orientation(int yawDeg, const float n[3], float q[4]) {
    const float a = 0.5f * (float)yawDeg * DEG2RAD;
    const float qy[4] = { 0.0f, sinf(a), 0.0f, cosf(a) };
    float q0[4] = { 0.0f, 0.0f, 0.0f, 1.0f };
    if (n[1] < -0.5f) { q0[0] = 1.0f; q0[3] = 0.0f; }                    // under a ceiling: half a turn about x
    else if (n[1] < 0.5f) {                                               // a side face: a quarter turn about up x n
        const float s = sqrtf(0.5f);
        q0[0] = n[2] * s; q0[1] = 0.0f; q0[2] = -n[0] * s; q0[3] = s;
    }
    QMul(q0, qy, q);
}

Vector3 Rot(const float q[4], Vector3 v) { return Vector3RotateByQuaternion(v, Quaternion{ q[0], q[1], q[2], q[3] }); }

// Why it can't go there ("" when it can): the rules a server applies too (hostserver.cpp OnFreeRequest), the reach and
// claims aside (the aim is within reach; single player has no claims on parts).
std::string Refusal(const Plot& plot, const FreeObj& o, bool charge) {
    const FreeKind* k = FreeCatalog_Get(o.kind);
    if (!k) return "no such object";
    if (plot.freeObjs.size() >= kFreeMaxPerPlot) return TextFormat("this plot holds %u free objects already", kFreeMaxPerPlot);
    if (!plot.freeFits(o, k->box)) return "it would go into a block";
    if (charge && !terrainTool.creative && inventory.count(k->item.c_str()) < 1) return TextFormat("needs 1 %s", k->item.c_str());
    return "";
}
} // namespace

bool FreeTool_On() { return buildTool.active && buildTool.freeKind >= 0 && FreeCatalog_Get(buildTool.freeKind) != nullptr; }
const FreeToolAim& FreeTool_Aim() { return aim; }
void FreeTool_ForgetWorld() { aim = FreeToolAim{}; pickPlot = nullptr; pickId = 0; }
void FreeTool_SetPickAim(Plot* plot, uint32_t id) { pickPlot = id ? plot : nullptr; pickId = plot ? id : 0; }

bool FreeTool_Pick(Planetoid& body, const DVec3& lo, Vector3 ld, float maxDist, Plot*& plot, uint32_t& id, float& dist) {
    plot = nullptr; id = 0; dist = maxDist;
    if (!body.plots) return false;
    for (auto& pl : body.plots->plots) {
        if (pl->freeObjs.empty()) continue;
        const Vector3 o = pl->toPlot(lo);
        const float of[3] = { o.x, o.y, o.z };
        const float df[3] = { Vector3DotProduct(ld, pl->east), Vector3DotProduct(ld, pl->up), Vector3DotProduct(ld, pl->north) };
        for (const FreeObj& f : pl->freeObjs) {
            const FreeKind* k = FreeCatalog_Get(f.kind);
            if (!k) continue;
            const float c[3] = { f.pos[0] / 128.0f, f.pos[1] / 128.0f, f.pos[2] / 128.0f };
            const float h[3] = { 0.5f * k->box[0], 0.5f * k->box[1], 0.5f * k->box[2] };
            float q[4], t = 0.0f;
            FreeRot_Decode(f.rot, q);
            if (FreeBox_Ray(c, h, q, of, df, dist, t) && t < dist) { dist = t; plot = pl.get(); id = f.id; }
        }
    }
    return id != 0;
}

bool FreeTool_Place(Plot& plot, const FreeObj& o, bool charge, std::string* why) {
    const std::string no = Refusal(plot, o, charge);
    if (!no.empty()) { if (why) *why = no; return false; }
    const FreeKind* k = FreeCatalog_Get(o.kind);
    if (charge && !terrainTool.creative && !inventory.remove(k->item.c_str(), 1)) { if (why) *why = TextFormat("needs 1 %s", k->item.c_str()); return false; }
    FreeObj add = o;
    add.id = 0;
    plot.addFree(add);
    return true;
}

bool FreeTool_Remove(Plot& plot, uint32_t id) {
    const auto it = std::find_if(plot.freeObjs.begin(), plot.freeObjs.end(), [id](const FreeObj& f) { return f.id == id; });
    if (it == plot.freeObjs.end()) return false;
    const FreeKind* k = FreeCatalog_Get(it->kind); // the refund's item, read before the object goes
    if (!plot.removeFree(id)) return false;
    if (!terrainTool.creative) {
        if (k) inventory.add(k->item.c_str(), 1);
        for (const InvSlot& s : plot.freeSpilled) if (!s.empty()) inventory.addAmount(s.id, s.amount(), s.heat); // (#3289 P11) its stored cells
    }
    plot.freeSpilled.clear();
    return true;
}

void FreeTool_Update(Scene& world, const PlayerInput& in) {
    aim = FreeToolAim{};
    if (!FreeTool_On()) return;
    if (in.enabled) {
        const int step = in.down(Act::Sprint) ? kYawFine : kYawStep;
        if (in.hit(Act::Rotate)) buildTool.freeYaw = (buildTool.freeYaw + step) % 360;
        if (in.hit(Act::Flip)) buildTool.freeYaw = (buildTool.freeYaw + 360 - step) % 360;
        if (in.hit(Act::BlueprintSave)) { buildTool.freeSnap = !buildTool.freeSnap; GameUI_Toast(buildTool.freeSnap ? "Snap on: 0.125 m steps" : "Snap off: where the crosshair is"); }
        if (in.hit(Act::BlueprintCycle)) { buildTool.freeAlign = !buildTool.freeAlign; GameUI_Toast(buildTool.freeAlign ? "On the surface: the object stands out of the face aimed at" : "Upright"); }
    }
    Planetoid* body = player.nearest;
    if (!body) return;
    const FreeKind* k = FreeCatalog_Get(buildTool.freeKind);
    Vector3 dir, ld; DVec3 lo;
    player.aimRay(world, *body, lo, ld, dir);
    float best = buildTool.reach;
    Plot* hitPlot = nullptr;
    Int3 hitCell{}, hitFace{};
    if (body->plots)
        for (auto& pl : body->plots->plots) {
            Int3 c, f; float d;
            if (pl->raycast(lo, ld, best, c, f, d)) { best = d; hitPlot = pl.get(); hitCell = c; hitFace = f; }
        }
    TerrainHit th;
    const bool terrain = RaycastTerrain(world, Ray{ world.camera.position, dir }, buildTool.reach * body->scale, th) && th.planetoid == body;
    const float terrainDist = terrain ? th.distance / body->scale : 1e30f; // body-local m, as the plots' rays

    Plot* plot = nullptr;
    float n[3] = { 0.0f, 1.0f, 0.0f };
    Vector3 hp{};          // the aimed point, plot metres
    Int3 anchor{};
    float plane = 0.0f;    // the face's plane along its normal axis (part faces: exact cell boundaries)
    int nAxis = 1;
    if (hitPlot && best <= terrainDist) {
        plot = hitPlot;
        hp = plot->toPlot(lo + DVec3(Vector3Scale(ld, best)));
        n[0] = (float)hitFace.x; n[1] = (float)hitFace.y; n[2] = (float)hitFace.z;
        nAxis = hitFace.x != 0 ? 0 : hitFace.y != 0 ? 1 : 2;
        const int c = nAxis == 0 ? hitCell.x : nAxis == 1 ? hitCell.y : hitCell.z;
        plane = (float)(c + (n[nAxis] > 0.0f ? 1 : 0)) * kCellSize;
        anchor = hitCell;
    } else if (terrain && body->plots) {
        plot = body->plots->plotFor(th.local, kGroundPlotReach, false);
        if (!plot) { aim.valid = false; aim.why = "free objects go on a build plot, or on the ground by one"; return; }
        hp = plot->toPlot(th.local);
        plane = hp.y;
        anchor = plot->cellAt(Vector3{ hp.x, hp.y - 0.05f, hp.z }); // the cell under its foot (no part: it never drops)
    } else return;

    // Upright stands on the plot's up whatever it is aimed at; surface align stands out of the face (a ground aim: up).
    float up[3] = { 0.0f, 1.0f, 0.0f };
    if (buildTool.freeAlign) { up[0] = n[0]; up[1] = n[1]; up[2] = n[2]; }
    float q[4];
    Orientation(buildTool.freeYaw, up, q);
    FreeObj o;
    o.kind = (uint16_t)buildTool.freeKind;
    FreeRot_Encode(q, o.rot);
    FreeRot_Decode(o.rot, q); // the stored rotation from here on: the server checks that one
    const float h[3] = { 0.5f * k->box[0], 0.5f * k->box[1], 0.5f * k->box[2] };
    const float e = FreeBox_Extent(h, q, n); // the centre's distance off the face
    const float hpa[3] = { hp.x, hp.y, hp.z };
    for (int i = 0; i < 3; ++i) {
        if (i == nAxis) { o.pos[i] = (int32_t)lroundf((plane + n[i] * e) * 128.0f); continue; }
        const float v = hpa[i] * 128.0f;
        o.pos[i] = buildTool.freeSnap ? (int32_t)lroundf(v / kSnapUnits) * kSnapUnits : (int32_t)lroundf(v);
    }
    o.anchor = anchor;
    aim.valid = true;
    aim.body = body;
    aim.plot = plot;
    aim.obj = o;
    for (int i = 0; i < 3; ++i) aim.normal[i] = n[i];
    aim.why = Refusal(*plot, o, true);
    aim.ok = aim.why.empty();

    if (!in.enabled || !in.hit(Act::Secondary)) return;
    if (!aim.ok) { GameUI_Toast(TextFormat("Can't place the %s: %s", k->name.c_str(), aim.why.c_str())); Audio_Play(Sfx::Error, 0.5f); return; }
    if (gFreeToolNetEdit) { gFreeToolNetEdit(*body, *plot, o, 0); Audio_Play(Sfx::Build, 0.5f, 1.2f); return; } // joined: the server checks, charges, adds
    std::string why;
    if (FreeTool_Place(*plot, o, true, &why)) Audio_Play(Sfx::Build, 0.5f, 1.2f);
    else { GameUI_Toast(TextFormat("Can't place the %s: %s", k->name.c_str(), why.c_str())); Audio_Play(Sfx::Error, 0.5f); }
}

namespace {
// The object's box under its plot's model (plot metres in double, #271), grown `pad` m: translucent faces and edges, the top
// face's diagonals when `cross` (refused: a cue beyond the colour, #1432).
void DrawBox(Planetoid& body, Scene& world, const Plot& plot, const FreeObj& o, float pad, Color fill, Color edge, bool cross) {
    const FreeKind* k = FreeCatalog_Get(o.kind);
    if (!k) return;
    float q[4];
    FreeRot_Decode(o.rot, q);
    const Vector3 c{ o.pos[0] / 128.0f, o.pos[1] / 128.0f, o.pos[2] / 128.0f };
    const Vector3 h{ 0.5f * k->box[0] + pad, 0.5f * k->box[1] + pad, 0.5f * k->box[2] + pad };
    Vector3 v[8];
    for (int i = 0; i < 8; ++i)
        v[i] = Vector3Add(c, Rot(q, { (i & 1) ? h.x : -h.x, (i & 2) ? h.y : -h.y, (i & 4) ? h.z : -h.z }));
    rlDrawRenderBatchActive();
    rlPushMatrix();
    rlMultMatrixf(MatrixToFloat(plot.cellModel(body, world.renderOrigin)));
    rlDisableBackfaceCulling();
    rlDisableDepthMask();
    if (fill.a > 0) {
        const int f[6][4] = { { 0, 1, 3, 2 }, { 4, 6, 7, 5 }, { 0, 2, 6, 4 }, { 1, 5, 7, 3 }, { 2, 3, 7, 6 }, { 0, 4, 5, 1 } };
        for (const auto& s : f) { DrawTriangle3D(v[s[0]], v[s[1]], v[s[2]], fill); DrawTriangle3D(v[s[0]], v[s[2]], v[s[3]], fill); }
    }
    const int e[12][2] = { { 0, 1 }, { 2, 3 }, { 4, 5 }, { 6, 7 }, { 0, 2 }, { 1, 3 }, { 4, 6 }, { 5, 7 }, { 0, 4 }, { 1, 5 }, { 2, 6 }, { 3, 7 } };
    for (const auto& s : e) DrawLine3D(v[s[0]], v[s[1]], edge);
    if (cross) { DrawLine3D(v[2], v[7], edge); DrawLine3D(v[3], v[6], edge); DrawLine3D(v[0], v[7], edge); DrawLine3D(v[1], v[6], edge); }
    rlDrawRenderBatchActive();
    rlEnableDepthMask();
    rlEnableBackfaceCulling();
    rlPopMatrix();
}
} // namespace

void FreeTool_Draw3D(Scene& world) {
    if (!buildTool.active) return;
    Planetoid* body = player.nearest;
    if (pickPlot && pickId && body) // LMB would pick it up
        for (const FreeObj& f : pickPlot->freeObjs)
            if (f.id == pickId) DrawBox(*body, world, *pickPlot, f, 0.02f, Color{ 0, 0, 0, 0 }, Fade(ORANGE, 0.8f), false);
    if (!FreeTool_On() || !aim.valid || !aim.plot || !aim.body) return;
    DrawBox(*aim.body, world, *aim.plot, aim.obj, 0.01f, aim.ok ? Fade(Ui().good, 0.28f) : Fade(Ui().bad, 0.30f), aim.ok ? Ui().good : Ui().bad, !aim.ok);
}

void FreeTool_DrawHUD() {
    const FreeKind* k = FreeCatalog_Get(buildTool.freeKind);
    if (!k) return;
    const int cx = GetScreenWidth() / 2;
    const char* line = TextFormat("FREE  %s  (1 %s, have %d)   turn %d   %s   %s", k->name.c_str(), k->item.c_str(), inventory.count(k->item.c_str()),
                                  buildTool.freeYaw, buildTool.freeSnap ? "snap 0.125 m" : "no snap", buildTool.freeAlign ? "on the surface" : "upright");
    DrawText(line, cx - MeasureText(line, 22) / 2, GetScreenHeight() - 150, 22, SKYBLUE);
    if (!aim.ok && !aim.why.empty()) {
        const char* no = TextFormat("can't place: %s", aim.why.c_str());
        DrawText(no, cx - MeasureText(no, 20) / 2, GetScreenHeight() - 124, 20, Ui().bad);
    }
    DrawText("Ctrl+wheel kind   R / V turn 15 (Shift: 1)   B snap   N on surface   RMB place   hold LMB pick up   G leave",
             10, GetScreenHeight() - 30, 20, Fade(RAYWHITE, 0.7f));
}
