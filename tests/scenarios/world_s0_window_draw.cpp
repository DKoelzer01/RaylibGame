// world/s0-window-draw (#5985): in a default world (#6014: nothing but the switch) the S0 window round the player is
// drawn, its surface is off the screen once the window goes, and it stays on screen over three window moves. A made-up source: a still
// channel 24 m wide running east from the start, its surface 1 m over the start's ground (nothing in the game calls
// s0world::SetMaker yet). Also the main thread's cost per frame, the worker's build and the size of the uploads.
#include "scenario.h"
#include "fallstrands.h"
#include "s0surface.h"
#include "s0world.h"
#include "voxel.h"
#include "waterfalls.h"
#include "weather.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <map>
#include <memory>
#include <string>
#include <tuple>

namespace {

constexpr int kRegion = 1024, kMid = kRegion / 2;
constexpr float kStepM = 80.0f; // east per move: past moveAt (64), inside what the window still answers (96)

struct Channel : s0sites::ColumnSource {
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) {
                const int y = cy * s0sites::kChunk + j - kMid;
                const bool wet = y >= -12 && y < 12;
                s0sites::Column c;
                c.bedUm = wet ? 4000000 : 8000000;
                c.depthUm = wet ? 2000000 : 0;
                out[j * s0sites::kChunk + i] = c;
            }
    }
};

struct State {
    s0world::Anchor anchor;
    bool haveAnchor = false;
    float surface = 0; // Channel's water surface, m from the body's centre
    Image on{}, dry{}; // with the surface; without it
    long frames = 0, tiles = 0, blank = 0, missed = 0;
    int originX = 0;
    uint64_t generation = 0;
} S;

// (#5985 slice 4) The channel with a step kFallX m east of the start: 1 m of water 4.5 m over the pool east of it.
constexpr int kFallX = 40;
struct StepChannel : s0sites::ColumnSource {
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) {
                const int x = cx * s0sites::kChunk + i - kMid, y = cy * s0sites::kChunk + j - kMid;
                const bool wet = y >= -12 && y < 12, upper = x < kFallX;
                s0sites::Column c;
                c.bedUm = !wet ? 13000000 : upper ? 9000000 : 5000000;
                c.depthUm = !wet ? 0 : upper ? 1500000 : 500000;
                out[j * s0sites::kChunk + i] = c;
            }
    }
};

template <class Water = Channel> void SetSource() {
    s0world::SetMaker([](const Planetoid& body, const s0world::Anchor& a) -> s0world::Job {
        const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.field);
        const float floor = a.radius + pf->elevation(a.up) - 5.0f;
        if (!S.haveAnchor) S.anchor = a;
        S.haveAnchor = true;
        S.surface = floor + 6.0f; // Channel: bed 4 m over the floor, 2 m of water
        return [floor](s0world::Region& r, std::string&) {
            r.source = std::make_shared<Water>();
            r.cfg.regionNx = r.cfg.regionNy = kRegion;
            r.cfg.layers = 16;
            r.floorRadius = floor;
            return true;
        };
    });
}

// body-local, x m east and y m north of the first anchor, z m over the real ground there
Vector3 OnGround(ScenarioCtx& c, float x, float y, float z) {
    const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(S.anchor.up, S.anchor.radius),
                                                  Vector3Add(Vector3Scale(S.anchor.east, x), Vector3Scale(S.anchor.north, y))));
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + z);
}

// over the channel x m east of the start, looking down it. Heights are over its surface, or the ground where that is
// higher: the channel is level and the ground is not (240 m east it is 25 m under the water).
void Look(ScenarioCtx& c, float x) {
    const auto over = [&](float e, float north, float z) {
        const Vector3 g = OnGround(c, e, north, 0.0f);
        return Vector3Scale(Vector3Normalize(g), std::max(Vector3Length(g), S.surface) + z);
    };
    c.camera(over(x - 14.0f, -10.0f, 14.0f), over(x + 4.0f, 0.0f, 0.0f), S.anchor.up);
}

void AtStart(ScenarioCtx& c) {
    if (S.haveAnchor) { Look(c, 0.0f); return; }
    const Vector3 d = c.spawnDirLocal();
    const Vector3 up = Vector3Normalize(Vector3CrossProduct(d, { 0.0f, 0.0f, 1.0f }));
    const float ground = c.field->radius + c.field->elevation(d);
    c.camera(Vector3Scale(d, ground + 20.0f), Vector3Scale(d, ground), up);
}

// mean difference of the middle third of two pictures, 0-255
double Changed(const Image& a, const Image& b) {
    double sum = 0;
    long n = 0;
    for (int y = a.height / 3; y < 2 * a.height / 3; y += 2)
        for (int x = a.width / 3; x < 2 * a.width / 3; x += 2, ++n) {
            const Color p = GetImageColor(a, x, y), q = GetImageColor(b, x, y);
            sum += (std::abs(p.r - q.r) + std::abs(p.g - q.g) + std::abs(p.b - q.b)) / 3.0;
        }
    return n ? sum / (double)n : 0.0;
}

// the most one frame's upload may be, MB
constexpr double kCapMB = (s0surface::kUploadBytes + 4.0 * s0surface::kMaxColumns * s0surface::kMaxColumns) / 1e6;

bool Drawing() {
    const s0world::World* w = s0world::Active();
    return w && w->view().now && w->view().now->tick >= 40 && s0surface::Window().frames > 20;
}

void Cost(ScenarioCtx& c, const char* when) {
    const s0surface::WindowStats& s = s0surface::Window();
    c.note(TextFormat("%s: %ld rebuilds; main thread per working frame last %.2f ms, mean %.2f ms, max %.2f ms; worker last %.1f ms, max %.1f ms",
                      when, s.uploads, s.lastMs, s.workFrames ? s.totalMs / (double)s.workFrames : 0.0, s.maxMs, s.buildMs, s.maxBuildMs));
    c.note(TextFormat("%s: %ld snapshots submitted; copy and submit last %.3f ms, mean %.3f ms, max %.3f ms", when, s.submits,
                      s.submitMs, s.submits ? s.totalSubmitMs / (double)s.submits : 0.0, s.maxSubmitMs));
    c.note(TextFormat("%s: %zu vertices; last rebuild %.2f MB, %ld tiles changed, %ld kept, %ld one quad; max %.2f MB a frame, all %.1f MB; %ld frames drawn",
                      when, s.vertices, s.lastMB, s.changed, s.kept, s.merged, s.maxFrameMB, s.totalMB, s.frames));
}

// The window mesh's lip faces: (region column east, north, face) -> the middle of the lip, body-local. twice: faces that
// are in more than one sheet.
using Lips = std::map<std::tuple<int, int, int>, DVec3>;
Lips LipsNow(int& twice) {
    Lips out;
    twice = 0;
    const s0surface::Falls f = s0surface::WindowFalls();
    if (!f.sheets) return out;
    const float cell = f.src.snap->cellM;
    const int ox = (int)std::lround(f.src.originX / cell), oy = (int)std::lround(f.src.originY / cell);
    for (const fallstrands::Sheet& sh : *f.sheets)
        for (int k = 0; k < sh.faces; ++k) {
            const fallstrands::Vertex &a = sh.v[(size_t)sh.faces + 1 + k], &b = sh.v[(size_t)sh.faces + 2 + k]; // row 1: the lip
            const DVec3 at = s0surface::Local(f.src, 0.5f * (a.x + b.x), 0.5f * (a.y + b.y), 0.5f * (a.z + b.z));
            twice += !out.emplace(std::make_tuple(ox + sh.lipColumn[k].first, oy + sh.lipColumn[k].second, (int)sh.face), at).second;
        }
    return out;
}

// (#5985) Each column edge of each window sheet: the lowest vertex seen from the lip down, that is before the first one
// inside the drawn ground (ground: where the source's beds are the drawn ground's), against the drawn water under the
// foot. worst: the most any edge ends over that water; 1e9 for a column without water there.
double SheetsEndOver(ScenarioCtx& c, bool ground, int& edges) {
    edges = 0;
    double worst = 0;
    const s0surface::Falls f = s0surface::WindowFalls();
    const s0world::World* w = s0world::Active();
    if (!f.sheets || !w || !w->view().now) return worst;
    const s0snap::Snapshot& now = *w->view().now;
    for (const fallstrands::Sheet& sh : *f.sheets)
        for (int k = 0; k <= sh.faces; ++k) {
            const auto at = [&](int r) -> const fallstrands::Vertex& { return sh.v[(size_t)r * (sh.faces + 1) + k]; };
            const fallstrands::Vertex& foot = at(fallstrands::kRows);
            const bool alongY = sh.face == s0snap::kWest || sh.face == s0snap::kEast;
            // an outer edge lies on a column line: take the column inside the sheet
            const float in = k == 0 ? 0.01f : k == sh.faces ? -0.01f : 0.0f;
            // a foot on the far line of its landing column: that column's water
            const float back = sh.face == s0snap::kEast || sh.face == s0snap::kNorth ? -0.01f : 0.01f;
            const int i = (int)std::floor((foot.x + (alongY ? back : in)) / now.cellM);
            const int j = (int)std::floor((foot.y + (alongY ? in : back)) / now.cellM);
            const bool wet = i >= 0 && j >= 0 && i < now.nx && j < now.ny && now.at(i, j).depthM > 0;
            const float water = wet ? now.at(i, j).surfM : -1e9f;
            float low = at(1).z;
            int buried = 0; // the row the ground covers
            for (int r = 2; r <= fallstrands::kRows; ++r) {
                const fallstrands::Vertex& v = at(r);
                if (ground && v.z > water + 0.3f &&
                    c.body->densityAt(s0surface::Local(f.src, v.x, v.y, v.z).toFloat()) >= ISO_LEVEL) {
                    buried = r;
                    break;
                }
                low = v.z;
            }
            if (const double over = wet ? (double)(low - water) : 1e9; over > 0.3)
                c.note(TextFormat("edge %d of %d: ends %.2f over water %.2f, covered at row %d (z %.2f, foot z %.2f)", k, sh.faces,
                                  over, water, buried, buried ? at(buried).z : 0.0f, foot.z));
            worst = std::max(worst, wet ? (double)(low - water) : 1e9);
            ++edges;
        }
    return worst;
}

// (#6033) The falls pictures by day, wherever on the planet the camera is (--day is the sun over the start: night at the
// real fall): 45 degrees or more up, from the camera's side.
void DaySun(ScenarioCtx& c, Vector3 eye, Vector3 target) {
    const Vector3 up = Vector3Normalize(target);
    Vector3 back = Vector3Subtract(eye, target);
    back = Vector3Normalize(Vector3Subtract(back, Vector3Scale(up, Vector3DotProduct(back, up))));
    Weather_Force((int)WeatherKind::Clear);
    c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(up, 0.8f), Vector3Scale(back, 0.6f))));
}

// The capture camera's fall (GPU job 1932): a real river over a 6.9 m step, with the game's own water source.
constexpr Vector3 kFallSpawn = { -0.0217068f, 0.3338621f, 0.9423720f }, kFallToward = { -0.0222400f, 0.3338621f, 0.9423595f };

void AtRealFall(ScenarioCtx& c) {
    const Vector3 d = Vector3Normalize(kFallSpawn), t = Vector3Normalize(kFallToward);
    const float r = c.field->radius;
    const Vector3 eye = Vector3Scale(d, r + c.field->elevation(d) + 16.0f), target = Vector3Scale(t, r + c.field->elevation(t) + 1.0f);
    c.camera(eye, target, d);
    DaySun(c, eye, target);
}

// (#6033) No picture before the ground round the camera is there.
bool Idle(ScenarioCtx& c) {
    c.waitingFor("an idle world (terrain streamed) for the picture");
    return WorldIdle();
}

} // namespace

SCENARIO("world/s0-window-draw") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 900.0;
    s.needsRender = true;
    s.step("a source", 60.0, [](ScenarioCtx& c) {
        S = State{};
        s0surface::gNoWindowTilesForTest = false;
        AtStart(c); // the window is made round the player
        SetSource();
        return true;
    });
    s.step("the window is drawn", 300.0, [](ScenarioCtx& c) {
        AtStart(c);
        return Drawing() && WorldIdle();
    });
    s.step("counted", 60.0, [](ScenarioCtx& c) {
        Look(c, 0.0f);
        if (c.t < 2.0) return false;
        const s0surface::WindowStats& st = s0surface::Window();
        s0world::Cover cover;
        c.check("S0 covers and is drawn", s0world::CoverNow(*c.body, cover));
        c.check("draw() issued its tiles", st.tiles > 0, std::to_string(st.tiles));
        c.check("the mesh has the channel", st.columns >= 24u * 200u, std::to_string(st.columns));
        c.check("an upload has a size", st.totalMB > 0.0, std::to_string(st.totalMB));
        c.check("a frame's upload is capped", st.maxFrameMB <= kCapMB, std::to_string(st.maxFrameMB));
        Cost(c, "standing");
        c.shot("1_window", 100.0);
        S.on = LoadImageFromScreen();
        s0surface::gNoWindowTilesForTest = true; // for the next step: the picture without the surface
        return true;
    });
    s.step("without the surface", 60.0, [](ScenarioCtx& c) {
        Look(c, 0.0f);
        if (c.t < 2.0) return false;
        S.dry = LoadImageFromScreen();
        s0surface::gNoWindowTilesForTest = false; // so a surface left behind would be drawn
        s0world::SetMaker(nullptr); // the window goes
        return true;
    });
    s.step("gone with the window", 60.0, [](ScenarioCtx& c) {
        Look(c, 0.0f);
        if (c.t < 1.0) return false;
        const long frames = s0surface::Window().frames;
        if (c.t < 2.0) { S.frames = frames; return false; }
        const Image back = LoadImageFromScreen();
        const double left = Changed(S.dry, back), surface = Changed(S.on, S.dry);
        c.check("the window's surface was on screen", surface > 2.0, TextFormat("%.2f", surface));
        c.check("nothing draws the window", frames == S.frames, std::to_string(frames - S.frames));
        c.check("its surface is off the screen", left < 0.5 * surface,
                TextFormat("from the picture without it %.2f, the surface %.2f", left, surface));
        c.shot("2_window_gone", 100.0);
        UnloadImage(back);
        UnloadImage(S.on);
        UnloadImage(S.dry);
        SetSource();
        return true;
    });
    s.step("drawn again", 300.0, [](ScenarioCtx& c) {
        Look(c, 0.0f);
        const s0surface::WindowStats& st = s0surface::Window();
        s0world::Cover cover;
        if (!Drawing() || !s0world::CoverNow(*c.body, cover) || c.t < 3.0) return false;
        S.frames = st.frames;
        S.tiles = st.tiles;
        S.missed = st.missed;
        S.originX = s0world::Active()->view().originX;
        S.generation = st.generation;
        return true;
    });
    for (int move = 1; move <= 3; ++move) {
        s.step("window move " + std::to_string(move), 200.0, [move](ScenarioCtx& c) {
            const s0surface::WindowStats& st = s0surface::Window();
            S.blank += st.frames == S.frames || st.tiles == S.tiles; // the frame since the last call drew no window
            S.frames = st.frames;
            S.tiles = st.tiles;
            Look(c, kStepM * (float)move);
            const s0world::World* w = s0world::Active();
            if (w->view().originX <= S.originX || st.generation == S.generation || c.t < 3.0) return false;
            s0world::Cover cover;
            const std::string n = "move " + std::to_string(move) + ": ";
            c.check(n + "the rebuilt mesh has the channel", st.columns >= 24u * 200u,
                    TextFormat("%zu columns, moved %d columns", st.columns, w->view().originX - S.originX));
            c.check(n + "tiles kept", st.kept > 0, TextFormat("%ld kept, %ld changed", st.kept, st.changed));
            c.check(n + "covered", s0world::CoverNow(*c.body, cover));
            c.check(n + "no frame without it", S.blank == 0 && st.missed == S.missed,
                    TextFormat("%ld frames, %ld passes", S.blank, st.missed - S.missed));
            S.originX = w->view().originX;
            S.generation = st.generation;
            Cost(c, "after the move");
            return true;
        });
        s.step("move " + std::to_string(move) + ": on screen", 60.0, [move](ScenarioCtx& c) {
            Look(c, kStepM * (float)move);
            if (c.t < 2.0) return false;
            c.shot("3_move_" + std::to_string(move), 100.0);
            S.on = LoadImageFromScreen();
            s0surface::gNoWindowTilesForTest = true; // for the next step
            return true;
        });
        s.step("move " + std::to_string(move) + ": without the surface", 60.0, [move](ScenarioCtx& c) {
            Look(c, kStepM * (float)move);
            if (c.t < 2.0) return false;
            const Image dry = LoadImageFromScreen();
            const double surface = Changed(S.on, dry);
            // 8: two pictures with no surface in view differ by up to about 3 (grass, wind); with it, 13 and more
            c.check("move " + std::to_string(move) + ": its surface is on screen", surface > 8.0, TextFormat("%.2f", surface));
            UnloadImage(dry);
            UnloadImage(S.on);
            s0surface::gNoWindowTilesForTest = false;
            const s0surface::WindowStats& st = s0surface::Window(); // the next move counts from here
            S.frames = st.frames;
            S.tiles = st.tiles;
            S.missed = st.missed;
            return true;
        });
    }
    s.step("cost", 10.0, [](ScenarioCtx& c) {
        const s0surface::WindowStats& st = s0surface::Window();
        c.metric("s0 window rebuilds", (double)st.uploads);
        c.metric("s0 window main thread mean (ms)", st.workFrames ? st.totalMs / (double)st.workFrames : 0.0, "ms");
        c.metric("s0 window main thread max (ms)", st.maxMs, "ms");
        c.metric("s0 window worker build max (ms)", st.maxBuildMs, "ms");
        c.metric("s0 window upload max per frame (MB)", st.maxFrameMB, "MB");
        c.check("a frame's upload stayed capped over the moves", st.maxFrameMB <= kCapMB, std::to_string(st.maxFrameMB));
        Cost(c, "in all");
        s0world::SetMaker(nullptr);
        return true;
    });
}

SCENARIO("world/s0-window-falls") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0", "1" } };
    s.timeout = 1500.0;
    s.needsRender = true;
    // looking back at the step from x m east of the start
    static const auto look = [](ScenarioCtx& c, float x) {
        const Vector3 eye = OnGround(c, x, -14.0f, 12.0f), target = OnGround(c, (float)kFallX, 0.0f, 2.0f);
        c.camera(eye, target, S.anchor.up);
        DaySun(c, eye, target);
    };
    constexpr float kNearM = (float)kFallX + 18.0f; // over the pool
    // 48 m and more past the window's centre once it is made round kNearM (moveAt 32), so the window moves; the fall stays in it
    constexpr float kMovedM = 112.0f;
    static Lips before;
    static double fromM = 0; // the mesh's box, east of the region's middle
    static long gone = 0, after = 0;
    s.step("to the real fall", 60.0, [](ScenarioCtx& c) {
        AtRealFall(c);
        if (c.t < 3.0) return false;
        s0world::SetMaker(s0world::PlanetMaker()); // the game's own source, its window made round the player here
        s0surface::gNoWindowTilesForTest = false;
        return true;
    });
    s.step("the real fall is drawn down to the water", 600.0, [](ScenarioCtx& c) {
        AtRealFall(c);
        const s0world::World* w = s0world::Active();
        const s0surface::Falls f = s0surface::WindowFalls();
        c.waitingFor(TextFormat("tick %lld, %ld frames drawn, %zu sheets built, %d drawn",
                                w && w->view().now ? (long long)w->view().now->tick : -1LL, s0surface::Window().frames,
                                f.sheets ? f.sheets->size() : (size_t)0, Waterfalls_WindowSheets()));
        if (!Drawing() || Waterfalls_WindowSheets() == 0 || c.t < 20.0 || !Idle(c)) return false;
        int edges = 0;
        const double over = SheetsEndOver(c, true, edges);
        c.check("a real fall is drawn", Waterfalls_WindowSheets() >= 1 && edges > 0,
                TextFormat("%d sheets, %d edges", Waterfalls_WindowSheets(), edges));
        c.check("no sheet ends above its water", edges > 0 && over <= 0.3, TextFormat("at most %.2f m over", over));
        c.shot("0_real_fall_day", 100.0);
        return true;
    });
    // (#6033) The trial's sheet at the same fall and camera, off then on: counted, not by eye.
    s.step("the trial's sheet is white streams", 120.0, [](ScenarioCtx& c) {
        AtRealFall(c);
        static Image off{};
        static double from = -1.0;
        static int want = 0;
        if (from < 0.0) {
            fallstrands::gTrialForce = want;
            Waterfalls_Reset(); // the sheets' vertices are the other kind
            from = c.t;
            return false;
        }
        c.waitingFor("2 s of the sheet, and an idle world");
        if (c.t < from + 2.0 || !WorldIdle() || Waterfalls_WindowSheets() == 0) return false;
        from = -1.0;
        if (want == 0) {
            off = LoadImageFromScreen();
            want = 1;
            return false;
        }
        Image on = LoadImageFromScreen();
        long changed = 0;
        for (int y = 0; y < on.height; ++y)
            for (int x = 0; x < on.width; ++x) {
                const Color a = GetImageColor(off, x, y), b = GetImageColor(on, x, y);
                changed += std::abs(a.r - b.r) + std::abs(a.g - b.g) + std::abs(a.b - b.b) > 30;
            }
        // The middle of the sheet as this camera sees it (screen fractions): white streams and, between them, dark water.
        long area = 0, whiteOff = 0, whiteOn = 0, darkOff = 0, darkOn = 0;
        for (int y = on.height * 55 / 100; y < on.height * 74 / 100; ++y)
            for (int x = on.width * 39 / 100; x < on.width * 59 / 100; ++x, ++area) {
                const Color a = GetImageColor(off, x, y), b = GetImageColor(on, x, y);
                whiteOff += std::min({ a.r, a.g, a.b }) > 140;
                whiteOn += std::min({ b.r, b.g, b.b }) > 140;
                darkOff += a.r < 60;
                darkOn += b.r < 60;
            }
        const double pct = 100.0 * (double)changed / (double)(on.width * on.height);
        bool blank = true; // a null GL run draws nothing: nothing to count
        for (int y = 0; y < on.height && blank; y += 8)
            for (int x = 0; x < on.width && blank; x += 8) blank = ColorToInt(GetImageColor(on, x, y)) == ColorToInt(GetImageColor(on, 0, 0));
        UnloadImage(off);
        UnloadImage(on);
        want = 0;
        fallstrands::gTrialForce = -1;
        Waterfalls_Reset();
        if (blank) { c.note("no picture (no GPU): the off/on count is skipped"); return true; }
        c.check("the trial changes the fall", pct >= 0.5, TextFormat("%.2f %% of the screen", pct));
        const double wOff = 100.0 * (double)whiteOff / (double)area, wOn = 100.0 * (double)whiteOn / (double)area;
        const double dOff = 100.0 * (double)darkOff / (double)area, dOn = 100.0 * (double)darkOn / (double)area;
        const char* counted = TextFormat("of the sheet's middle %.1f %% white with it, %.1f %% without; %.1f %% dark with it, %.1f %% without",
                                         wOn, wOff, dOn, dOff);
        c.note(counted);
        c.check("the trial's fall is whiter", wOn >= 20.0 && wOn >= 1.2 * wOff, counted);
        c.check("dark water shows between its streams", dOn >= 4.0 && wOn <= 70.0 && dOn >= 3.0 * dOff, counted);
        return true;
    });
    s.step("a source with a step", 60.0, [](ScenarioCtx& c) {
        AtStart(c);
        if (c.t < 3.0) return false; // back at the start before the source is made round the player
        S = State{};
        s0surface::gNoWindowTilesForTest = false;
        AtStart(c);
        SetSource<StepChannel>();
        return true;
    });
    s.step("the window's fall is drawn", 300.0, [](ScenarioCtx& c) {
        if (!S.haveAnchor) { AtStart(c); return false; }
        look(c, kNearM);
        // 10 s first: the lip's height follows the water's depth (measured: 0.16 m between here and after the move)
        if (!Drawing() || Waterfalls_WindowSheets() == 0 || c.t < 10.0 || !Idle(c)) return false;
        c.check("a window fall is drawn", Waterfalls_WindowSheets() >= 1, std::to_string(Waterfalls_WindowSheets()));
        int edges = 0;
        const double over = SheetsEndOver(c, false, edges); // this source's beds are not the ground's
        c.check("its sheet reaches the water", edges > 0 && over <= 0.3, TextFormat("%d edges, at most %.2f m over", edges, over));
        c.shot("1_window_fall_day", 100.0);
        int twice = 0;
        before = LipsNow(twice);
        fromM = s0surface::WindowFalls().src.originX;
        S.originX = s0world::Active()->view().originX;
        gone = after = 0;
        c.note(TextFormat("before the move: window origin column %d, %zu lip faces, %d sheets drawn", S.originX, before.size(),
                          Waterfalls_WindowSheets()));
        return true;
    });
    s.step("and after a window move", 200.0, [](ScenarioCtx& c) {
        look(c, kMovedM);
        gone += Waterfalls_WindowSheets() == 0; // the frame since the last call
        const s0surface::Falls f = s0surface::WindowFalls();
        if (!f.sheets || s0world::Active()->view().originX <= S.originX || f.src.originX <= fromM || ++after < 60 || !Idle(c)) return false;
        int twice = 0;
        const Lips now = LipsNow(twice);
        double across = 0, up = 0;
        size_t same = 0;
        for (const auto& [face, at] : now) {
            const auto was = before.find(face);
            if (was == before.end()) continue;
            const Vector3 d = (at - was->second).toFloat();
            const float rise = Vector3DotProduct(d, S.anchor.up);
            across = std::max(across, (double)Vector3Length(Vector3Subtract(d, Vector3Scale(S.anchor.up, rise))));
            up = std::max(up, (double)std::fabs(rise));
            ++same;
        }
        const int sheets = (int)f.sheets->size(), drawn = Waterfalls_WindowSheets();
        c.check("the window moved", s0world::Active()->view().originX > S.originX,
                TextFormat("origin column %d -> %d", S.originX, s0world::Active()->view().originX));
        c.check("the sheet is present", sheets >= 1 && drawn >= 1, TextFormat("%d sheets built, %d drawn", sheets, drawn));
        c.check("no frame without it", gone == 0, TextFormat("%ld frames", gone));
        c.check("in the same place", same == before.size() && now.size() == before.size() && across < 0.05 && up < 0.25,
                TextFormat("%zu of %zu lip faces (%zu now), moved at most %.3f m across, %.3f m up", same, before.size(), now.size(), across, up));
        c.check("drawn once", twice == 0 && drawn == sheets,
                TextFormat("%d faces in two sheets, %d sheets drawn of %d", twice, drawn, sheets));
        c.shot("2_after_the_move_day", 100.0);
        return true;
    });
    s.step("done", 10.0, [](ScenarioCtx&) { s0world::SetMaker(nullptr); return true; });
}
