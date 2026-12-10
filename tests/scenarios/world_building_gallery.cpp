// world/building-gallery (#3244 E15): 12 v2 buildings (one per kind, cultures cycling) built forced round the start
// (seed 42, as world/structure-plans) with Structures_TestGalleryV2: at least 10 built, each noted with its set, parts,
// interior ground and issue count. Then a walk-by: 2.0 s of sim at each building, camera 12 m above it and 22 m to one
// side looking down at 3 m, one grab 1.0 s after arriving, then a door and a ground-floor window close-up (7 m / 3.5 m out).
// Close, inside, ground and balcony frames are taken with
// foliage off (grass hid the facades); RAYLIBGAME_GALLERY_ONLY picks the visited indices.
// Camera distances grow with the building's size (halfSpan over 5 m).
#include "scenario.h"
#include "player.h"
#include "foliage.h"
#include "structures.h"
#include "trees.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

static std::vector<StructurePlanResult> gGallery;
static int gVisit = 0;          // step 2: the building being visited
static double gVisitT = -1.0;  // step 2: c.T when the visit started (-1: not arrived yet)
static bool gGrabDone = false; // step 2: this visit's grab taken
static int gPhase = 0;         // step 2: close frames started (0..2)
static int gDetail = 0;        // step 2: door/window close-ups (0 door due, 1 door shown, 2 window due, 3 window shown, 4 done)
static double gCloseWait = -1.0; // step 2: c.T when the close camera moved
static int gShot = 0;           // step 2: the next extra close-up in GalleryShots()
static double gShotT = -1.0;   // step 2: c.T when that close-up's camera moved (-1: not yet)

// (#3244 part 12) Extra close-ups of one building: eye and target in metres from the building's centre at floor level,
// along (side, up, fwd) as the walk-by builds them. Grabbed as gallery-NN-<name> after the window frame.
// RAYLIBGAME_GALLERY_CAM="13:gantry:8,3,0,0,3,0;9:corbel:..." adds shots without a rebuild (camera tuning).
struct GalleryShot { int idx; std::string name; float e[3]; float t[3]; };
static const std::vector<GalleryShot>& GalleryShots() {
    static std::vector<GalleryShot> shots = [] {
        std::vector<GalleryShot> v = {
            // (tuned on frames, part 12) the features the walk-by's fixed stops don't show
            { 13, "gantry-a",   { 18.f, 4.f, 10.f },  { 6.f, 2.5f, 0.f } },  // gantry, three-quarter view
            { 13, "gantry-b",   { 18.f, 4.f, -10.f }, { 6.f, 2.5f, 0.f } },  // gantry, the other three-quarter view
            { 13, "gantry-top", { 10.f, 13.f, 0.f },  { 6.f, 0.f, 0.5f } },  // gantry from above: runways and bridge
            { 13, "string",     { -10.f, 3.5f, 3.f }, { 0.f, 3.5f, 0.f } },  // string course between the storeys
            { 12, "jetty-d",    { 4.f, 3.f, -12.f },  { 0.f, 3.5f, 0.f } },  // jetty facade, square on
            { 12, "jetty-f",    { 13.f, 5.f, -9.f },  { 0.f, 3.f, 0.f } },   // jetty facade, three-quarter view
            { 9,  "corbel-c",   { 9.f, 2.f, 6.f },    { 3.f, 3.f, 0.f } },   // eave, cornice and corbels from below
        };
        const char* e = getenv("RAYLIBGAME_GALLERY_CAM");
        std::string s = e ? e : "";
        size_t at = 0;
        while (at < s.size()) {
            const size_t end = std::min(s.find(';', at), s.size());
            const std::string one = s.substr(at, end - at);
            at = end + 1;
            GalleryShot g{};
            char name[32] = "";
            if (sscanf(one.c_str(), "%d:%31[^:]:%f,%f,%f,%f,%f,%f", &g.idx, name, &g.e[0], &g.e[1], &g.e[2], &g.t[0], &g.t[1], &g.t[2]) == 8) { g.name = name; v.push_back(g); }
        }
        return v;
    }();
    return shots;
}

// (#3244) RAYLIBGAME_GALLERY_ONLY="0,9,13": visit only these gallery indices (a quick look at a few buildings); unset: all
static bool GalleryWanted(int i) {
    const char* e = getenv("RAYLIBGAME_GALLERY_ONLY");
    if (!e || !*e) return true;
    const std::string s = std::string(",") + e + ",";
    return s.find("," + std::to_string(i) + ",") != std::string::npos;
}

SCENARIO("world/building-gallery") {
    s.tags = { "world", "gallery" };
    s.world = ScenarioWorld::Planet; // (the sandbox's plane is at sea level: no site is built there)
    s.args = { "--day" };
    s.timeout = 560.0;
    s.step("14 v2 buildings round the start", 200.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        const Vector3 home = c.spawnDirLocal(); // (round the start: the player may not be placed yet on a slow machine, #1555)
        const Vector3 here = Vector3Scale(home, c.field->radius + c.field->elevation(home));
        gGallery = Structures_TestGalleryV2(c.world, *c.body, here, 14);
        for (const StructurePlanResult& r : gGallery) {
            c.note(TextFormat("gallery %s parts %d ground %d issues %d", r.set.c_str(), r.parts, r.groundInside, (int)r.issues.size()));
            for (const std::string& q : r.issues) c.note("  issue " + q);
        }
        // (#3244) no tree between the camera (12 m up, 22 m to the side) and a building: a 28 m clearing round each one
        if (c.body->trees) for (const StructurePlanResult& r : gGallery) c.body->trees->addClearing(r.centerLocal, 28.0f);
        c.check("at least 12 of the 14 built", gGallery.size() >= 12, TextFormat("%d built", (int)gGallery.size()));
        return true;
    });
    s.step("walk-by: 2.0 s of sim at each building, one grab each", 300.0, [](ScenarioCtx& c) {
        while (gVisitT < 0.0 && gVisit < (int)gGallery.size() && !GalleryWanted(gVisit)) ++gVisit;
        if (gVisit >= (int)gGallery.size()) { foliageEnabled = true; return true; }
        if (gVisitT < 0.0) { // arriving: frame the building, start its 2.0 s
            if (!WorldIdle()) { c.waitingFor("the cleared tree tiles to rebuild"); return false; }
            const StructurePlanResult& r = gGallery[gVisit];
            const float out = std::max(0.0f, r.halfSpan - 5.0f); // (extra distance for a building bigger than a 10 m one)
            const Vector3 up = Vector3Normalize(r.centerLocal);
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, Vector3{ 0, 1, 0 }));
            c.camera(Vector3Add(r.centerLocal, Vector3Add(Vector3Scale(up, 12.0f), Vector3Scale(side, 22.0f + out))),
                     Vector3Add(r.centerLocal, Vector3Scale(up, 3.0f)), up);
            gVisitT = c.T;
            gGrabDone = false;
            gDetail = 0;
            foliageEnabled = true; // the overview frame shows the site as played
            return false;
        }
        if (!gGrabDone && c.T - gVisitT >= 1.0) { c.grab(TextFormat("gallery-%02d", gVisit)); gGrabDone = true; }
        // (#3244) two close frames from opposite sides (7 m up, 14 m out, looking at 2 m), so detail reads
        for (int ph = 0; ph < 2; ++ph)
            if (gGrabDone && gPhase == ph && c.T - gVisitT >= 1.6 + 0.6 * ph) {
                const StructurePlanResult& r = gGallery[gVisit];
                const float out = std::max(0.0f, r.halfSpan - 5.0f); // (extra distance for a building bigger than a 10 m one)
                const Vector3 up = Vector3Normalize(r.centerLocal);
                const Vector3 side = Vector3Scale(Vector3Normalize(Vector3CrossProduct(up, Vector3{ 0, 1, 0 })), ph == 0 ? -1.0f : 1.0f);
                c.camera(Vector3Add(r.centerLocal, Vector3Add(Vector3Scale(up, 7.0f), Vector3Scale(side, 14.0f + out))),
                         Vector3Add(r.centerLocal, Vector3Scale(up, 2.0f)), up);
                gPhase = ph + 1;
                foliageEnabled = false; // (#3244) close frames: no grass or trees in front of the facade
                gCloseWait = c.T;
            }
        if (gDetail == 0 && gPhase >= 1 && gCloseWait > 0 && c.T - gCloseWait >= 0.3) {
            c.grab(TextFormat("gallery-%02d-close%d", gVisit, gPhase)); gCloseWait = -1.0;
        }
        // (#3244, window-depth check) four frames from INSIDE: eye height at the building's centre, looking along +-side / +-fwd
        for (int ph = 2; ph < 6; ++ph)
            if (gPhase == ph && c.T - gVisitT >= 1.6 + 0.6 * ph) {
                const StructurePlanResult& r = gGallery[gVisit];
                const Vector3 up = Vector3Normalize(r.centerLocal);
                const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, Vector3{ 0, 1, 0 }));
                const Vector3 fwd = Vector3CrossProduct(side, up);
                const Vector3 dir = ph == 2 ? side : ph == 3 ? Vector3Negate(side) : ph == 4 ? fwd : Vector3Negate(fwd);
                const Vector3 eye = Vector3Add(r.centerLocal, Vector3Scale(up, 1.4f));
                c.camera(eye, Vector3Add(eye, Vector3Scale(dir, 3.0f)), up);
                gPhase = ph + 1;
                foliageEnabled = false; // (#3244) close frames: no grass or trees in front of the facade
                gCloseWait = c.T;
            }
        // four ground-level frames from outside (eye 1.4 m, 6 m out from the centre, looking at it): the facades and their windows
        for (int ph = 6; ph < 10; ++ph)
            if (gPhase == ph && c.T - gVisitT >= 1.6 + 0.6 * ph) {
                const StructurePlanResult& r = gGallery[gVisit];
                const float out = std::max(0.0f, r.halfSpan - 5.0f); // (extra distance for a building bigger than a 10 m one)
                const Vector3 up = Vector3Normalize(r.centerLocal);
                const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, Vector3{ 0, 1, 0 }));
                const Vector3 fwd = Vector3CrossProduct(side, up);
                const Vector3 dir = ph == 6 ? side : ph == 7 ? Vector3Negate(side) : ph == 8 ? fwd : Vector3Negate(fwd);
                // (eye 3.2 m: on the uphill side the site's batter rises 1 in 2 from the wall, so a 1.4 m eye stood in the bank; part 12:
                // at 11 m the uphill stop can still clip into a steep hillside)
                const Vector3 eye = Vector3Add(r.centerLocal, Vector3Add(Vector3Scale(up, 3.2f), Vector3Scale(dir, -(11.0f + out))));
                c.camera(eye, Vector3Add(r.centerLocal, Vector3Scale(up, 1.8f)), up);
                gPhase = ph + 1;
                foliageEnabled = false; // (#3244) close frames: no grass or trees in front of the facade
                gCloseWait = c.T;
            }
        // the 2-storey buildings (12, 13): four frames at balcony height (5.5 m up, 9 m out, looking at 4 m) from the four sides
        if (gVisit >= 12)
            for (int ph = 10; ph < 14; ++ph)
                if (gPhase == ph && c.T - gVisitT >= 1.6 + 0.6 * ph) {
                    const StructurePlanResult& r = gGallery[gVisit];
                    const float out = std::max(0.0f, r.halfSpan - 5.0f); // (extra distance for a building bigger than a 10 m one)
                    const Vector3 up = Vector3Normalize(r.centerLocal);
                    const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, Vector3{ 0, 1, 0 }));
                    const Vector3 fwd = Vector3CrossProduct(side, up);
                    const Vector3 dir = ph == 10 ? side : ph == 11 ? Vector3Negate(side) : ph == 12 ? fwd : Vector3Negate(fwd);
                    const Vector3 eye = Vector3Add(r.centerLocal, Vector3Add(Vector3Scale(up, 5.5f), Vector3Scale(dir, -(9.0f + out))));
                    c.camera(eye, Vector3Add(r.centerLocal, Vector3Scale(up, 4.0f)), up);
                    gPhase = ph + 1;
                    foliageEnabled = false; // (#3244) close frames: no grass or trees in front of the facade
                    gCloseWait = c.T;
                }
        // (#3244 part 11) a door and a ground-floor window close-up (7 m / 3.5 m out), each grabbed 0.3 s later
        const double tDoor = gVisit >= 12 ? 11.6 : 9.6, tWindow = gVisit >= 12 ? 12.2 : 10.2;
        if (gDetail == 0 && c.T - gVisitT >= tDoor) { // the door frame
            const StructurePlanResult& r = gGallery[gVisit];
            const Vector3 up = Vector3Normalize(r.centerLocal);
            if (r.hasDoor) {
                // (#3244 part 12) the door with the most clear space in front (Structures_TestGalleryV2), from as far as it is
                // clear (2..6 m), the eye about 1.6 m over the floor (the door head is 2.25 m), looking at the door's middle
                c.camera(Vector3Add(Vector3Add(r.doorLocal, Vector3Scale(r.doorOut, r.doorDist)), Vector3Scale(up, -0.65f)),
                         Vector3Add(r.doorLocal, Vector3Scale(up, -1.0f)), up);
                foliageEnabled = false; // (#3244) close frames: no grass or trees in front of the facade
                gDetail = 1;
                gCloseWait = c.T;
            } else gDetail = 2; // no door: straight to the window
        }
        if (gDetail == 2 && c.T - gVisitT >= tWindow) { // the window frame
            const StructurePlanResult& r = gGallery[gVisit];
            const Vector3 up = Vector3Normalize(r.centerLocal);
            if (r.hasWindow) {
                c.camera(Vector3Add(Vector3Add(r.windowLocal, Vector3Scale(r.windowOut, 3.5f)), Vector3Scale(up, 1.0f)),
                         Vector3Add(r.windowLocal, Vector3Scale(up, -0.5f)), up);
                foliageEnabled = false; // (#3244) close frames: no grass or trees in front of the facade
                gDetail = 3;
                gCloseWait = c.T;
            } else gDetail = 4;
        }
        if (gCloseWait > 0 && c.T - gCloseWait >= 0.3 && (gDetail == 1 || gDetail == 3)) {
            c.grab(TextFormat("gallery-%02d-%s", gVisit, gDetail == 1 ? "door" : "window"));
            gCloseWait = -1.0;
            gDetail += 1;
        }
        if (c.T - gVisitT >= tWindow + 0.5) {
            // (#3244 part 12) this building's extra close-ups, one after the other, each grabbed 0.4 s after its camera moved
            const std::vector<GalleryShot>& shots = GalleryShots();
            while (gShotT < 0.0 && gShot < (int)shots.size() && shots[gShot].idx != gVisit) ++gShot;
            if (gShot < (int)shots.size()) {
                const GalleryShot& g = shots[gShot];
                if (gShotT < 0.0) {
                    const StructurePlanResult& r = gGallery[gVisit];
                    const Vector3 up = Vector3Normalize(r.centerLocal);
                    const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, Vector3{ 0, 1, 0 }));
                    const Vector3 fwd = Vector3CrossProduct(side, up);
                    auto at = [&](const float* q) { return Vector3Add(r.centerLocal, Vector3Add(Vector3Scale(side, q[0]), Vector3Add(Vector3Scale(up, q[1]), Vector3Scale(fwd, q[2])))); };
                    c.camera(at(g.e), at(g.t), up);
                    foliageEnabled = false;
                    gShotT = c.T;
                } else if (c.T - gShotT >= 0.4) {
                    c.grab(TextFormat("gallery-%02d-%s", gVisit, g.name.c_str()));
                    gShotT = -1.0;
                    ++gShot;
                }
                return false;
            }
            ++gVisit; gVisitT = -1.0; gPhase = 0; gDetail = 0; gCloseWait = -1.0; gShot = 0; gShotT = -1.0;
        }
        return false;
    });
}
