#ifndef ARTDRAW_H
#define ARTDRAW_H

// Art models on the GPU (#2454): the renderer side of art::ArtModel (artmodel.h, the Art session's CPU side). Instances
// are submitted each frame before the shadow pass (Scene::onSubmitModels), cast shadows in the near cascades, and are drawn
// lit like the instance batch (sun, shadows, headlamp, ambient, fog) at the end of the frame's world drawing. The GPU copy
// of a model (vertex arrays, textures) is made on first use and again whenever its generation changes (hot reload).
//
// toRender: the model's model-space -> render-space transform (its object transform, then the body's localModel relative
// to world.renderOrigin): a model is metres across, so floats inside it are fine at planet scale.

#include <raylib.h>
#include <memory>

namespace art { struct ArtModel; struct Pose; }
class Scene;

// The frame's submissions start empty (scene.cpp, before Scene::onSubmitModels).
void ArtDraw_BeginFrame();
// A colour multiplied into one material's base colour for one instance: one .glb with a light-grey "head" material
// covers stone, copper and iron tools (#1449 composed tools). material: an index into ArtModel::materials, -1 = none.
struct ArtTint { int material = -1; float rgb[3] = { 1, 1, 1 }; };
// One instance this frame, from Scene::onSubmitModels. pose: its nodes (art::SampleClip / BlendPoses); null = the rest
// pose. Skinned meshes are skinned on the GPU from the pose's joint matrices; other meshes follow their posed node.
void ArtDraw_Submit(const std::shared_ptr<const art::ArtModel>& model, const Matrix& toRender, const ArtTint& tint = {},
                    const art::Pose* pose = nullptr);
// The submitted instances into one shadow cascade (scene.cpp's renderCascade), with its view-projection.
void ArtDraw_DrawDepth(const Matrix& viewProj);
// The submitted instances, lit, into the main pass; clears the list. Inside onDraw3D's lighting (scene.cpp).
void ArtDraw_Flush(Scene& world);
// (#2511) One model drawn at once under the current BeginMode3D camera, for the first-person viewmodel (it clears depth and
// draws under its own camera after the main pass, out of the queue's reach). toView: model space -> that camera's space.
// light: the viewmodel's light factor (Viewmodel_Light), shaded as its boxes are (display colour x light x a fixed
// view-space face term): no sun, shadows or fog. Returns 1 when drawn (0: culled, no shader, no model).
int ArtDraw_DrawNow(const std::shared_ptr<const art::ArtModel>& model, const Matrix& toView, float light, const ArtTint& tint = {},
                    const art::Pose* pose = nullptr);
int ArtDraw_LastCount();     // instances drawn by the last flush (frustum-culled ones not counted)
int ArtDraw_CachedModels();   // models with a GPU copy
void ArtDraw_Unload();

#endif
