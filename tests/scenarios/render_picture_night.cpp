// render/picture-sanity-night (#3342): night, two views (surface, water).
#include "picture_views.h"

SCENARIO("render/picture-sanity-night") {
    s.tags = { "world" };
    s.world = ScenarioWorld::Planet;
    s.needsRender = true;
    s.args = { "--sun-elev", "-30" };
    s.timeout = 240.0;
    PictureViews(s, false, PictureLimits{});
}
