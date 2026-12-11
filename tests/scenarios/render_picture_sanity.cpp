// render/picture-sanity (#3342): noon, sun 80 degrees up, three views (surface, water toward the horizon,
// cave mouth), picture numbers from pictureCheck. Limits = measured max over 3 runs plus a margin
// (over-bright and speckle: max(2 x, +50 px); flicker share: +0.02; a measured 0 gets the +50 / 0.02 floor).
#include "picture_views.h"

SCENARIO("render/picture-sanity") {
    s.tags = { "world" };
    s.world = ScenarioWorld::Planet;
    s.needsRender = true;
    s.args = { "--sun-elev", "80" };
    s.timeout = 240.0;
    // GUESS: measured over-bright 0, speckle 12, flicker 0.0008 on NVIDIA GeForce RTX 5070, 2026-12-09
    const PictureLimits surface{ 50, 62, 0.021 };
    // GUESS: measured over-bright 445..450, speckle 18..21, flicker 0.00001..0.00003 on NVIDIA GeForce RTX 5070, 2026-12-09
    // (the over-bright pixels are the thin ring line across the sky)
    const PictureLimits water{ 900, 71, 0.021 };
    // GUESS: measured over-bright 0, speckle 16, flicker 0..0.00004 on NVIDIA GeForce RTX 5070, 2026-12-09
    const PictureLimits cave{ 50, 66, 0.021 };
    PictureViews(s, true, surface, water, cave);
}
