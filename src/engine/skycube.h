#pragma once
#include <raylib.h>

// (#5307) Cubemap faces from a 4x3 cross image, for LoadTextureCubemap(..., CUBEMAP_LAYOUT_LINE_VERTICAL).
// raylib 5.5's own cross path counts mip levels on the whole 1:6 strip, two more than a face has, and the upload then
// reads past the buffer. Here the strip holds exactly the levels of one square face: level by level, six faces each.
// The face size must be a power of two. The caller owns the result (UnloadImage); data is null for any other input.
Image CubeStripFromCross(Image cross);
