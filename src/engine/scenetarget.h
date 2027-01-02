#ifndef SCENETARGET_H
#define SCENETARGET_H

// Scene target with reverse-Z (#135): the 3D world draws into an offscreen framebuffer with a 32-bit float
// depth buffer (+ stencil for the water), the same sample count as the window, using glClipControl
// (GL 4.5 / ARB_clip_control) with a [0, 1] depth range, an infinite far plane with depth 1 at the near
// plane and 0 at infinity, and GL_GREATER. Float depth is close to logarithmic that way: centimetres up
// close and metres at 100 km+ in one range, so the far / mid / near passes with their own depth ranges
// and the depth clears between them are not needed (Scene::drawScene draws one pass when this is on).
// Then the colour is resolved to a single-sample texture and drawn to the window by a fullscreen pass (works
// whatever the window's format and sample count); the HUD and the hands draw on the window as before.
//
// Off (old passes) without clip control or the framebuffer, or with RAYLIBGAME_REVZ=0.

#include <raylib.h>
#include <vector>
#include "taa.h"

bool SceneTarget_Available();
// Binds the target (created / resized to the window), sets reverse-Z depth state and clears it.
bool SceneTarget_Begin(Color clear);   // false: not available (or the target failed): draw the old passes
// Replaces the current projection (after BeginMode3D) with the infinite reversed one of the same field
// of view, aspect and near plane.
void SceneTarget_ApplyProjection();
// Contact shadows (#137): the sun direction in view space and the strength (0: none) for this frame's composite.
void SceneTarget_SetContact(Vector3 sunView, float strength);
// Hi-Z occlusion culling (#134): this frame's view-projection (render space, after SceneTarget_ApplyProjection); at
// SceneTarget_End the resolved depth becomes a min-depth pyramid. SceneTarget_HiZ gives the latest pyramid and the
// view-projection it was drawn with (false: none yet, or RAYLIBGAME_HIZ=0).
void SceneTarget_SetHiZView(Matrix viewProj);
bool SceneTarget_HiZ(unsigned& tex, int& w, int& h, int& levels, Matrix& viewProj);
long long SceneTarget_Frame();    // frames ended so far (the one being drawn has this number)
long long SceneTarget_HiZFrame(); // the frame the current pyramid was built in (-1: none)
// Restores the standard depth state and copies the colour to the window.
void SceneTarget_End();
// (#2581) Before the translucent pass: clears only the scene's alpha to 0. The premultiplied translucent blend then leaves
// each pixel's coverage in alpha, and the composite fades SSAO and contact shadows (measured on the opaque depth behind
// the glass) by it. Not called (nothing translucent this frame): the composite ignores alpha. No-op without HDR.
void SceneTarget_ClearCoverage();
// (#6033) true: keeps the coverage as it is while opaque things are drawn after something translucent that wrote it (their
// alpha of 1 would read as covered and cost them contact shadows and AO). Where they lie over that surface's pixels they
// keep its coverage, so those stay faded there. false: writes again. No-op without coverage.
void SceneTarget_HoldCoverage(bool hold);
// (#1164) The opaque scene so far (colour, depth) resolved for screen-space reflections; drawing continues into the target.
bool SceneTarget_ResolveOpaque(unsigned& colorTex, unsigned& depthTex, int& w, int& h);
// (#3342) The last composited frame's HDR colour, before the tonemap: RGBA floats, row-major, w*h pixels (the single-sample
// resolve texture SceneTarget_End filled). Call it outside Begin..End, on the main thread (a scenario's picture check).
// False: no HDR scene target (RAYLIBGAME_REVZ=0, RAYLIBGAME_HDR=0, null GL) or no frame ended yet. A stall (readback): not for play.
bool SceneTarget_ReadHdr(std::vector<float>& rgba, int& w, int& h);
void SceneTarget_Unload();
// #131 the tonemap curve (0 knee - the default, today's look -, 1 Khronos PBR Neutral, 2 AgX approx, 4 ACES, 5 clip): Settings sets it; RAYLIBGAME_TONEMAP wins.
void SceneTarget_SetTonemap(int curve);
int SceneTarget_Tonemap();
void SceneTarget_SetBrightness(float ev); // (#1166) Settings > Brightness: stops, -1..+1
// (#5604) Settings > Effects; RAYLIBGAME_SSAO, _CONTACT_SHADOWS and _BLOOM win. The getter gives what draws.
void SceneTarget_SetPostEffects(bool ssao, bool contact, bool bloom);
void SceneTarget_PostEffects(bool& ssao, bool& contact, bool& bloom);
// (#1610) Settings > Anti-aliasing: the scene target's MSAA samples (0: none) and FXAA (after the tonemap). Live: a new
// sample count re-creates the target at the next frame. Force (--aa) makes later Set calls no-ops (benches, captures).
// (#3430, #1924 B2) taa: the temporal mode (--aa taa, Settings value 4): the scene is drawn with one sample (samples and fxaa are
// ignored), its projection jittered, and SceneTarget_End resolves it against the history (resources/post/taa.fs). Not the default.
void SceneTarget_SetAntiAliasing(int samples, bool fxaa, bool taa = false);
void SceneTarget_ForceAntiAliasing(int samples, bool fxaa, bool taa = false);
void SceneTarget_InEffect(int& samples, bool& fxaa, bool& taa, float& scale, int& tonemap); // (#5170) the scene's, for the start-up settings line
int SceneTarget_Samples();
bool SceneTarget_Fxaa();
// (#3383, #1924) Render scale: the 3D scene is drawn at round(output x scale) per side (0.25..1) and the last pass upscales it
// to the window (Catmull-Rom, or the FXAA pass when FXAA is on); hands, HUD and screenshots stay at the window's size. 1: the
// old path, bit for bit. Settings sets it (live: the target is re-created at the next frame); RAYLIBGAME_RENDER_SCALE
// (0.5 or 50 = half) and --render-scale (SceneTarget_ForceRenderScale) win. RAYLIBGAME_UPSCALE=bilinear: the A/B filter.
void SceneTarget_SetRenderScale(float scale);
void SceneTarget_ForceRenderScale(float scale);
// (#3410, #1924 B1) TAA groundwork, on in the TAA mode (#3430) or with RAYLIBGAME_TAA_JITTER=1 (the jitter and the previous camera
// without a resolve; =0 in the TAA mode holds the jitter at zero for A/Bs and still pictures). On,
// SceneTarget_ApplyProjection shifts the picture by a Halton(2, 3) sub-pixel offset in pixels of the scene target (the render
// size). Anything that reads the camera's projection for geometry (culling frusta, Hi-Z) calls SceneTarget_PlainProjection(),
// which is rlGetMatrixProjection() without the jitter (and exactly that when the jitter is off). The previous camera is kept in
// the ground body's frame (taa.h), so the reprojection survives a render-origin shift and the body's spin and orbit.
Matrix SceneTarget_PlainProjection();
bool SceneTarget_TaaJitterOn();
int SceneTarget_TaaJitter(float& jx, float& jy);    // the last applied offset in render pixels; returns its frame index (-1: none yet)
int SceneTarget_TaaFrameIndex();                    // frames ended since the last reset (the Halton index)
void SceneTarget_ResetHistory();                    // no history next frame and the Hi-Z pyramid is invalid for this frame: teleport, respawn, load, warp, recorder start (#4223, #4842)
bool SceneTarget_TaaHistoryValid();                 // this frame's reprojection maps onto a previous frame
bool SceneTarget_TaaResetPending();                   // (#4223 B3) a reset was asked for and no frame consumed it yet
Matrix SceneTarget_TaaReprojection();               // this frame's un-jittered clip -> the previous frame's (valid with the flag)
const Taa::Stored& SceneTarget_TaaPrevious();       // last frame's camera, body-local
bool SceneTarget_TaaMode();                         // (#3430) the Anti-aliasing mode is TAA (whether or not the resolve could run)
bool SceneTarget_TaaResolved();                     // the last frame ran the resolve (the shader, depth and history targets exist)
// The last resolve's output (the history texture just written), RGB floats, row-major, w*h pixels, after the tonemap (0..1). A stall
// (readback): for scenarios. False: no resolve has run since the target was created.
bool SceneTarget_ReadTaaOutput(std::vector<float>& rgb, int& w, int& h);
// Once a frame after SceneTarget_ApplyProjection: this frame's camera, last frame's in THIS frame's render space (null: its
// body is gone or another one) and this frame's, stored for the next. dt: the frame gap in seconds.
void SceneTarget_TaaFrame(const Taa::Pose& cur, const Taa::Pose* prevInNow, const Taa::Stored& storeNow, double dt);
float SceneTarget_RenderScale();                 // the scale in effect
void SceneTarget_RenderSize(int& w, int& h);     // the scene target's size now (0, 0 before the first frame)
void SceneTarget_OutputSize(int& w, int& h);     // the window size the last frame was upscaled to
// (#4268 B4) Jitter offset: render pixels -> output pixels; a non-positive size passes that axis through.
void TaaJitterToOutputPixels(float jx, float jy, int renderW, int renderH, int outW, int outH, float& ox, float& oy);
// (#4268 B4) History textures' size: the output size, or the render size when unknown.
void TaaHistorySize(int renderW, int renderH, int outW, int outH, int& w, int& h);

#endif
