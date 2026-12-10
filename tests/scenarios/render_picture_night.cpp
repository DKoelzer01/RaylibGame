// render/picture-sanity-night (#3342): night, two views (surface, water).
#include "picture_views.h"

SCENARIO("render/picture-sanity-night") {
    s.tags = { "world" };
    s.world = ScenarioWorld::Planet;
    s.needsRender = true;
    s.args = { "--sun-elev", "-30" };
    s.timeout = 240.0;
    // GUESS: measured over-bright 0, speckle 18, flicker 0 on NVIDIA GeForce RTX 5070, 2026-12-09
    const PictureLimits surface{ 50, 68, 0.02 };
    // GUESS: measured over-bright 454..457, speckle 24..26, flicker 0..0.00001 on NVIDIA GeForce RTX 5070, 2026-12-09
    // (the over-bright pixels are the thin ring line across the sky)
    const PictureLimits water{ 914, 76, 0.021 };
    PictureViews(s, false, surface, water);
}
