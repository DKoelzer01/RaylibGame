#pragma once
#include <string>
// Grab the rendered screen, downscale to `width` px wide, PNG-encode it, base64.
// savePath: when non-empty the PNG bytes are written there ("" = do not save).
// Returns "" when no window is ready or encoding fails.
std::string PtFrame_GrabBase64(int width, const std::string& savePath);
