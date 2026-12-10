// ui/pause-grass (#511): the single-player pause menu stops everything on screen, grass first. At the seed-42 start
// (grassland) the camera looks down at the grass 1.7 m over the ground; the game pauses as Esc does (gameState 2), and two
// frames 120 frames apart are compared: no pixel may move, and neither the animation clock (GameClock) nor the simulation
// (SimTime) may advance. Then the game resumes and the same comparison must show the grass moving, so a still screen
// means a pause, not a view without grass in it. Frames are counted, not sim seconds: behind the menu sim time stands.
#include "scenario.h"
#include "player.h"
#include "world.h"
#include <raymath.h>

extern int gameState; // main.cpp: 1 play, 2 the pause menu

namespace {
struct St { Image first{}; long frame0 = 0; double clock0 = 0.0, sim0 = 0.0; double pausedPct = -1.0; };
St st;

// The view: from 1.7 m over the start, looking 3 m ahead and down at the grass.
void Look(ScenarioCtx& c) {
    const Vector3 up = c.spawnDirLocal();
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const float ground = c.field->radius + c.field->elevation(up);
    const Vector3 eye = Vector3Scale(up, ground + 1.7f);
    const Vector3 at = Vector3Add(Vector3Scale(up, ground), Vector3Scale(t1, 3.0f));
    c.camera(eye, at, up);
}
// % of pixels that changed by more than `by` in any channel since st.first. Behind the menu `by` is 0: its dark overlay
// leaves swaying grass a change of a few levels, under --test-pause's 8 (which therefore passed whatever the grass did),
// and a frozen frame draws bit-identically.
// maskName: when pixels moved, a white-on-black mask of them is written to the run's folder under that name.
double MovedPct(int by, const char* maskName = nullptr) {
    Image now = LoadImageFromScreen();
    long moved = 0, total = 0;
    if (now.width == st.first.width && now.height == st.first.height) {
        Color* a = (Color*)st.first.data; const Color* b = (const Color*)now.data;
        total = (long)now.width * now.height;
        for (long i = 0; i < total; ++i) {
            const bool m = abs(a[i].r - b[i].r) > by || abs(a[i].g - b[i].g) > by || abs(a[i].b - b[i].b) > by;
            moved += m ? 1 : 0;
            if (maskName) a[i] = m ? WHITE : BLACK; // (st.first is done with: reused as the mask)
        }
        if (maskName && moved) ExportImage(st.first, (Scenario_RunDir() + "/" + maskName).c_str());
    }
    UnloadImage(now);
    return total ? 100.0 * moved / total : 100.0;
}
void Mark(ScenarioCtx& c) {
    if (st.first.data) UnloadImage(st.first);
    st.first = LoadImageFromScreen();
    st.frame0 = c.frame; st.clock0 = GameClock(); st.sim0 = SimTime();
}
}

SCENARIO("ui/pause-grass") {
    s.tags = { "ui", "visual", "planet" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 120.0;
    s.needsRender = true;
    s.step("look down at the grass at the start", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        Look(c);
        return c.T > 2.0 && WorldIdle();
    });
    s.step("pause (as Esc does)", 10.0, [](ScenarioCtx& c) {
        Look(c);
        if (c.t < 1.0) return false;
        gameState = 2;
        return true;
    });
    s.step("paused: nothing moves over 120 frames", 30.0, [](ScenarioCtx& c) {
        static long settle = -1;
        if (settle < 0) settle = c.frame;
        if (c.frame - settle < 120) return false; // the menu's fade-in done
        // Streaming goes on behind the menu (chunk and grass-tile builds swap in): that is not animation, so the window
        // counts only while the world stays idle from its first frame to its last; otherwise it starts again.
        c.waitingFor("120 idle frames behind the pause menu");
        if (!WorldIdle()) { if (st.first.data) { UnloadImage(st.first); st.first = Image{}; } return false; }
        if (!st.first.data) { Mark(c); return false; }
        if (c.frame - st.frame0 < 120) return false;
        st.pausedPct = MovedPct(0, "paused_moved.png");
        c.eq("the game is paused", gameState, 2);
        c.eq("the animation clock stood (s)", GameClock() - st.clock0, 0.0);
        c.eq("the simulation stood (s)", SimTime() - st.sim0, 0.0);
        c.eq("% of pixels that changed at all while paused", st.pausedPct, 0.0);
        c.shot("paused", 100.0); // a picture to check by eye that grass fills the view
        return true;
    });
    s.step("resume", 10.0, [](ScenarioCtx& c) { gameState = 1; Look(c); return c.t > 1.0; });
    s.step("playing: the grass moves over 120 frames", 30.0, [](ScenarioCtx& c) {
        Look(c);
        static bool marked = false;
        if (!marked) { marked = true; Mark(c); return false; }
        if (c.frame - st.frame0 < 120) return false;
        const double pct = MovedPct(8);
        c.gt("% of pixels that moved while playing (grass in view, swaying)", pct, 0.5);
        c.gt("the animation clock ran (s)", GameClock() - st.clock0, 0.5);
        UnloadImage(st.first); st.first = Image{};
        return true;
    });
}
