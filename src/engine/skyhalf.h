#ifndef SKYHALF_H
#define SKYHALF_H

#include <raylib.h>

// (#4884) RAYLIBGAME_SKY_HALF=1 (default off): the atmosphere dome (sky and clouds) is shaded at half resolution into its
// own target and upsampled; the pixels of the sun disc are shaded at full resolution.
bool SkyHalf_On();
// Draws `dome` (its material already set up with the atmosphere shader and this frame's uniforms) that way, into the
// bound framebuffer and viewport, with the caller's depth state (the two full-resolution draws are the same cube as the
// plain dome). `upsample`: resources/skyhalf.fs. False: nothing was drawn (no shader or target); draw the dome plainly.
bool SkyHalf_Draw(Model& dome, const Shader& upsample, Vector3 sunDir, Vector3 camPos, Vector3 planetCentre, float planetRadius);
void SkyHalf_Unload();

#endif
