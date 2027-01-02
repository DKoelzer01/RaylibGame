#pragma once
#include <cstddef>
// Picture metrics (#3342): numbers a frame must meet without a baseline image. Own implementation (not adapted from miplands).

// RGBA float frame: 4 floats per pixel, row-major, w*h pixels. HDR scene target read back before the tonemap.
long Picture_NonFinite(const float* rgba, int w, int h);          // pixels with any of r,g,b,a NaN or Inf
long Picture_OverBrightF(const float* rgba, int w, int h, float limit); // finite pixels whose luma 0.2126r+0.7152g+0.0722b > limit
// RGBA 8-bit frame: 4 bytes per pixel, row-major. Luma (integer) = (54*r + 183*g + 19*b) >> 8, 0..255.
long Picture_OverBright8(const unsigned char* rgba, int w, int h, int limit); // pixels with luma >= limit
long Picture_Speckles(const unsigned char* rgba, int w, int h, int minDiff);  // interior pixels (all 8 neighbours exist) whose luma >= (max luma of the 8 neighbours) + minDiff
// Three frames from a still camera, same size. A pixel flickers when the middle frame differs from BOTH neighbours by more than threshold
// (max abs difference over r,g,b, in 0..255) while the two neighbours agree with each other (their max abs difference <= threshold).
// Returns flickering pixels / (w*h), 0..1; 0 when w*h <= 0.
double Picture_FlickerShare(const unsigned char* prev, const unsigned char* mid, const unsigned char* next, int w, int h, int threshold);
// Pixels in half-open rect [x0,x1) x [y0,y1) (clamped) whose r,g,b each differ from the reference
// (sr,sg,sb) by at most tol. Reference is sampled from the screen, never a fixed sky constant. 0 if null or w/h <= 0.
long Picture_SkyNear(const unsigned char* rgba, int w, int h, int x0, int y0, int x1, int y1, int sr, int sg, int sb, int tol);
// 1/0 bytes, rectW*rectH row-major over the clamped rect: 1 iff max abs diff of r,g,b vs reference <= tol. No-op if null or w/h <= 0 or empty rect.
void Picture_SkyMask(const unsigned char* rgba, int w, int h, int x0, int y0, int x1, int y1, int sr, int sg, int sb, int tol, unsigned char* out);
// Count of cur && !settled over count bytes; 0 if either is null.
long Picture_SkyTransient(const unsigned char* cur, const unsigned char* settled, size_t count);
