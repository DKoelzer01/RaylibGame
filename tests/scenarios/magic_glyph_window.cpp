// magic/glyph-window (#3793): at a transmutation circle the glyph window is opened, a seal is drawn on its canvas and
// two signs are quick-picked. Pictures of the same view before and after (shots/before.png, shots/open.png); counted:
// the stroke-coloured pixels on the canvas in each, the window on screen, and the drawing starting purification.
#include "scenario.h"
#include "buildtool.h"
#include "glyphui.h"
#include "inventory.h"
#include "magicsight.h"
#include "playersession.h"
#include "plots.h"
#include "ritual.h"
#include "sealrecognizer.h"
#include "tome.h"
#include "playerrecord.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <random>

namespace {
struct State { Image before{}; long mark = 0; } st;

// Pixels within 12 of the stroke colour (glyphui.cpp: 235, 225, 160) inside r.
int InkPixels(const Image& im, Rectangle r) {
    int n = 0;
    for (int y = std::max(0, (int)r.y); y < std::min(im.height, (int)(r.y + r.height)); ++y)
        for (int x = std::max(0, (int)r.x); x < std::min(im.width, (int)(r.x + r.width)); ++x) {
            const Color c = GetImageColor(im, x, y);
            if (abs(c.r - 235) <= 12 && abs(c.g - 225) <= 12 && abs(c.b - 160) <= 12) ++n;
        }
    return n;
}
}

SCENARIO("magic/glyph-window") {
    s.tags = { "magic", "ritual", "ui", "visual", "factory" }; // "factory": the runner's part that carries the magic ones
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.needsRender = true;
    s.timeout = 90.0;

    s.step("circle at spawn, page, reagents", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        const Vector3 up = c.spawnDirLocal();
        const Vector3 ground = Vector3Scale(up, c.field->radius + c.field->elevation(up) + 0.05f);
        terrainTool.creative = true;
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* plot = c.body->plots->plotFor(ground, 0.0f, true);
        c.check("the circle is placed", BuildTool_Place(*c.body, *plot, { PartType::TransmutationCircle, { 0, 0, 0 }, 0 }, false));
        int team = Teams_Of(PlayerId_Local());
        if (!team) team = Teams_CreateSolo(PlayerId_Local(), "Player");
        c.check("the tome and the rituals load", Tome_Load() && Ritual_Load());
        Tome_Team(team).Grant("circle_rituals");
        LocalSession().inventory.add("essence_aether", 8);
        LocalSession().inventory.add("essence_life", 8);
        LocalSession().inventory.add("essence_rot", 1);
        LocalSession().magic.aspects["aether"] = 10.0f; // the two sigils of the shipped rituals are unlocked
        LocalSession().magic.aspects["water"] = 10.0f;
        LocalSession().magic.burden = 60.0f;
        st.mark = c.frame;
        return true;
    });
    s.step("before: window closed", 10.0, [](ScenarioCtx& c) {
        if (c.frame - st.mark < 30) return false;
        c.check("the window starts closed", !GlyphUI_IsOpen());
        st.before = LoadImageFromScreen();
        c.shot("before", 100.0); // pictures to look at; no baseline judgement
        GlyphUI_TestOpen();
        st.mark = c.frame;
        return true;
    });
    s.step("draw and pick", 10.0, [](ScenarioCtx& c) {
        if (c.frame - st.mark < 5) return false;
        c.check("the window stays open", GlyphUI_IsOpen());
        const float side = GlyphUI_TestCanvas().width;
        c.gt("canvas side px", side, 200.0);
        std::mt19937 rng(42);
        for (const Stroke& k : SynthesizeSeal("aether", "mend", {}, 0, 0.05f, { side * 0.5f, side * 0.5f }, side * 0.42f, rng))
            GlyphUI_TestStroke(k);
        c.check("quick pick takes a sigil", GlyphUI_TestPick("water"));
        c.check("quick pick takes a verb", GlyphUI_TestPick("shape"));
        st.mark = c.frame;
        return true;
    });
    s.step("after: window open", 10.0, [](ScenarioCtx& c) {
        if (c.frame - st.mark < 10) return false;
        const Rectangle w = GlyphUI_TestWindow(), canvas = GlyphUI_TestCanvas();
        c.check("the window is on screen", w.x >= 0 && w.y >= 0 && w.x + w.width <= GetScreenWidth() && w.y + w.height <= GetScreenHeight(),
                TextFormat("%.0f,%.0f %.0fx%.0f on %dx%d", w.x, w.y, w.width, w.height, GetScreenWidth(), GetScreenHeight()));
        Image after = LoadImageFromScreen();
        const int was = InkPixels(st.before, canvas), now = InkPixels(after, canvas);
        UnloadImage(after);
        UnloadImage(st.before);
        c.shot("open", 100.0);
        c.metric("stroke-coloured pixels before", was, "px");
        c.metric("stroke-coloured pixels open", now, "px");
        c.gt("stroke pixels added on the canvas", now - was, 500.0);
        GlyphUI_TestCastDrawing();
        return true;
    });
    s.step("the drawing starts purification", 10.0, [](ScenarioCtx& c) {
        c.check("the window closed on the cast", !GlyphUI_IsOpen());
        c.check("the aether essence is spent", LocalSession().inventory.count("essence_aether") == 0);
        c.lt("burden after the cure", LocalSession().magic.burden, 60.0);
        return true;
    });
}
