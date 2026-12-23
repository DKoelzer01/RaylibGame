// temporary probe (wip only): why river columns within the half width start dry.
#include "scenario.h"
#include "rivers.h"
#include "s0terrain.h"
#include "voxel.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <string>

SCENARIO("world/s0-dryprobe") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 900.0;
    s.record = false;
    s.step("probe", 800.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const float R = f.radius;
        const RiverNetwork* net = f.rivers();
        Vector3 at = s0terrain::DirAt(0.0f, 0.0f, R);
        for (int step = 0; step < 5; ++step) {
            s0terrain::Table t;
            std::string why;
            if (!s0terrain::SampleGround(f, nullptr, s0terrain::Centred(at, 192, 192), t, &why)) return true;
            int river = 0, dry = 0, carve = 0, carveOuter = 0, carveInner = 0, shelf = 0, rock = 0, rockBand = 0;
            int hist[5] = {}, rhist[5] = {};
            double over = 0, out = 0, maxCarve = 0, maxShelf = 0, maxRock = 0, rockOver = 0, carveOver = 0;
            for (int j = 0; j < t.ny; ++j)
                for (int i = 0; i < t.nx; ++i) {
                    const size_t q = (size_t)j * t.nx + i;
                    if (t.river[q].widthM <= 0.0f) continue;
                    ++river;
                    const Vector3 d = t.columnDir(i, j, R);
                    const RiverNetwork::Hit hit = net->nearest(d, 60.0f);
                    const float bed = t.floorM + (float)((double)t.bedUm[q] * 1e-6), o = bed - hit.level;
                    if (t.riverUm[q] + t.lakeUm[q] > 0) continue;
                    ++dry;
                    const float r = hit.dist / std::max(0.1f, hit.halfWidth), elev = f.elevation(d, 0.0f);
                    over += o; out += r;
                    ++hist[std::clamp((int)(o / 0.3f), 0, 4)];
                    ++rhist[std::clamp((int)(r * 5.0f), 0, 4)];
                    if (elev >= hit.level - 0.02f) {
                        ++carve; maxCarve = std::max<double>(maxCarve, o); carveOver += o;
                        (r >= 0.85f ? carveOuter : carveInner)++;
                        if (r < 0.85f && carveInner <= 6)
                            c.note("inner: r " + std::to_string(r) + " half " + std::to_string(hit.halfWidth) + " elev-level " + std::to_string(elev - hit.level) + " bed-level " + std::to_string(o) + " carve-level " + std::to_string(net->carve(d, 1e5f) - hit.level));
                        continue;
                    }
                    // the lowest run of solid from under the generated height: does it end under the level (air over it)?
                    const PlanetField::Column3D c3 = [&] { PlanetField::Column3D x = f.terrain3DColumn(d, elev); x.river = f.riverChannel(d); return x; }();
                    auto solid = [&](float alt) { return f.densityNoCaves(Vector3Scale(d, R + alt), R + alt, elev, &c3) >= ISO_LEVEL; };
                    float a = elev - 3.0f;
                    while (a < bed && solid(a)) a += 0.1f;
                    if (a < hit.level) {
                        ++shelf; maxShelf = std::max<double>(maxShelf, o);
                        if (shelf <= 6) c.note("shelf: r " + std::to_string(r) + " elev-level " + std::to_string(elev - hit.level) + " first air-level " + std::to_string(a - hit.level) + " bed-level " + std::to_string(o) + " band " + std::to_string(c3.mask));
                    } else {
                        ++rock; maxRock = std::max<double>(maxRock, o); rockOver += o; rockBand += c3.mask > 0.0f;
                        if (rock <= 6) c.note("rock: r " + std::to_string(r) + " elev-level " + std::to_string(elev - hit.level) + " bed-level " + std::to_string(o) + " band " + std::to_string(c3.mask));
                    }
                }
            c.note("step " + std::to_string(step) + ": river " + std::to_string(river) + " dry " + std::to_string(dry) + " mean over " + std::to_string(over / std::max(1, dry)) + " mean r " + std::to_string(out / std::max(1, dry)));
            c.note("  carve " + std::to_string(carve) + " (r>=0.85 " + std::to_string(carveOuter) + ", inner " + std::to_string(carveInner) + ", max " + std::to_string(maxCarve) + " mean " + std::to_string(carveOver / std::max(1, carve))
                   + "); rock " + std::to_string(rock) + " (band " + std::to_string(rockBand) + ", max " + std::to_string(maxRock) + " mean " + std::to_string(rockOver / std::max(1, rock)) + "); shelf " + std::to_string(shelf) + " (max " + std::to_string(maxShelf) + ")");
            std::string h = "  over 0.3 m bins:", rh = "  r fifths:";
            for (int k = 0; k < 5; ++k) { h += " " + std::to_string(hist[k]); rh += " " + std::to_string(rhist[k]); }
            c.note(h + ";" + rh);
            for (int m = 0; m < 80; m += 4) {
                const RiverNetwork::Hit hit = net->nearest(at, 60.0f);
                if (!hit.found) break;
                at = Vector3Normalize(Vector3Add(at, Vector3Scale(hit.down, 4.0f / R)));
            }
        }
        return true;
    });
}
