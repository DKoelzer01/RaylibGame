// render/picture-sanity (#3342): noon, sun 80 degrees up, three views (surface, water toward the horizon,
// cave mouth), picture numbers from pictureCheck; limits report-only for now (GUESS limits come from the
// first runner run).
#include "picture_views.h"

SCENARIO("render/picture-sanity") {
    s.tags = { "world" };
    s.world = ScenarioWorld::Planet;
    s.needsRender = true;
    s.args = { "--sun-elev", "80" };
    s.timeout = 240.0;
    PictureViews(s, true, PictureLimits{});
}
