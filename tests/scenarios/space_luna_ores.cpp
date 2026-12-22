// space/luna-ores (#1276, Plan 13 step 4): the running world's Luna places anorthite pockets and no ore its world file
// (resources/data/worlds/luna.txt, `resources`) does not list. 20000 Fibonacci-sphere points 10 m under Luna's surface
// are asked of Luna's own field (PlanetField::oreKind), so the path covered is the one generateWorld builds: world file
// -> Planetoid::profile -> setBodyResources. Nothing is drawn or walked on; only the field is read.
#include "scenario.h"
#include "voxel.h"
#include "world.h"
#include "worldprofile.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <string>

SCENARIO("space/luna-ores") {
    s.tags = { "space", "world" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 120.0;
    s.step("sample Luna's ores", 30.0, [](ScenarioCtx& c) {
        // No idle-world wait: the field and the profile exist as soon as the world does, and nothing streamed is read.
        const Planetoid* luna = nullptr;
        for (Planetoid* b : Planetoid::All()) if (b->kind == BodyKind::Moon && b->name == "luna") luna = b;
        if (!luna) { c.fail("no body named luna"); return true; }
        const PlanetField* f = dynamic_cast<const PlanetField*>(luna->field.get());
        if (!f || !luna->profile) { c.fail("luna has no planet field or no world profile"); return true; }
        const auto& listed = luna->profile->resources;

        constexpr int kSamples = 20000;
        int anorthite = 0, unlisted = 0;
        std::string firstUnlisted;
        for (int i = 0; i < kSamples; ++i) {
            const float y = 1.0f - 2.0f * (i + 0.5f) / kSamples, rr = sqrtf(std::max(0.0f, 1.0f - y * y)), a = 2.39996323f * (float)i;
            const Vector3 dir = { rr * cosf(a), y, rr * sinf(a) };
            const int k = f->oreKind(Vector3Scale(dir, f->radius + f->elevation(dir) - 10.0f), 10.0f);
            if (k < 0) continue;
            const char* item = PlanetField::OreKindName(k);
            const std::string name = item ? item : "?";
            if (name == "anorthite") ++anorthite;
            if (std::find(listed.begin(), listed.end(), name) == listed.end()) { ++unlisted; if (firstUnlisted.empty()) firstUnlisted = name; }
        }
        c.metric("anorthite hits in 20000 samples", anorthite, "", false);
        c.gt("anorthite hits 10 m under Luna's surface", anorthite, 0);
        c.check("no ore outside Luna's world file resources", unlisted == 0,
                TextFormat("%d samples of an unlisted ore%s%s", unlisted, unlisted ? ", first " : "", firstUnlisted.c_str()));
        return true;
    });
}
