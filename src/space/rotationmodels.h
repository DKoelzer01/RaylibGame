#ifndef ROTATIONMODELS_H
#define ROTATIONMODELS_H

// Rotation models (#159, #1269): shafts, cogwheels and hand cranks drawn turning at the speed the factory reports
// (Factory::RotationSpeeds), and the turning part on top of the rotation machines (the millstone's runner stone, the saw's
// blade, the press's flywheel). A slowed network visibly turns slower. Plots within 48 m of the camera.

class Scene;
void RotationModels_Draw3D(Scene& world);
int RotationModels_DrawnCount(); // tests: parts drawn last frame
// (#5966) The degrees a part at `rpm` is drawn turning in a frame of `dt` seconds: its real speed up to kMaxDrawnTurn, under
// half the pitch of the finest teeth (16, on a large cogwheel: 22.5 degrees), so a fast cog never seems to stand or go back.
constexpr float kMaxDrawnTurn = 9.0f;
float RotationModels_DrawnTurn(float rpm, float dt);

#endif
