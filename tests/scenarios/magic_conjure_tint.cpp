// magic/conjure-tint (#2868): conjured mana fields take their kind's colour. A row of fire, life and storm fields, pictured
// before and after from one view (shots/before.png, shots/tinted.png); counted: the pixels that changed, by hue. A second
// view (shots/close-pair.png, no check) shows a fire and a water field 4.5 m apart, inside one terrain node's reach.
#include "scenario.h"
#include "conjurefield.h"
#include "mana.h"
#include "player.h"
#include "simclock.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cstdlib>

namespace {
struct State { Vector3 feet{}, up{}, fwd{}, right{}; Image before{}; long mark = 0; } st;

Vector3 At(float f, float r, float u) {
    return Vector3Add(st.feet, Vector3Add(Vector3Scale(st.fwd, f), Vector3Add(Vector3Scale(st.right, r), Vector3Scale(st.up, u))));
}
void Look(ScenarioCtx& c, float dir) { c.camera(At(-3.0f * dir, 0.0f, 4.0f), At(14.0f * dir, 0.0f, 2.5f), st.up); }
}

SCENARIO("magic/conjure-tint") {
    s.tags = { "magic", "terrain", "visual", "gpu-only" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day", "--no-hud" }; // no HUD: the target label's orange text would count
    s.needsRender = true;
    s.timeout = 90.0;

    s.step("the view without fields", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        if (st.mark == 0) {
            if (c.T < 1.0 || !WorldIdle()) return false;
            st.feet = c.body->toLocalD(player.position).toFloat();
            st.up = c.body->dirToLocal(Vector3Normalize(player.up));
            const Vector3 f = c.body->dirToLocal(player.forward);
            st.fwd = Vector3Normalize(Vector3Subtract(f, Vector3Scale(st.up, Vector3DotProduct(f, st.up))));
            st.right = Vector3Normalize(Vector3CrossProduct(st.fwd, st.up));
            st.mark = c.frame;
        }
        Look(c, 1.0f);
        if (c.frame - st.mark < 60 || !WorldIdle()) return false;
        st.before = LoadImageFromScreen();
        c.shot("before", 100.0);
        if (!Mana_Loaded()) Mana_Load();
        const char* row[] = { "fire", "life", "storm" };
        for (int i = 0; i < 3; ++i) {
            const int kind = Mana_Find(row[i]);
            c.check(TextFormat("%s is a mana kind", row[i]), kind >= 0);
            c.check(TextFormat("%s field conjured", row[i]),
                    ConjuredField_Conjure(*c.body, At(14.0f, 11.0f * (float)(i - 1), 2.5f), 2.0f, 60.0, SimTime(), kind) != 0);
        }
        // Behind the player, out of the first view's nodes: two kinds 4.5 m apart.
        ConjuredField_Conjure(*c.body, At(-14.0f, -2.25f, 2.5f), 2.0f, 60.0, SimTime(), Mana_Find("fire"));
        ConjuredField_Conjure(*c.body, At(-14.0f, 2.25f, 2.5f), 2.0f, 60.0, SimTime(), Mana_Find("water"));
        st.mark = c.frame;
        return true;
    });
    s.step("three kinds standing", 20.0, [](ScenarioCtx& c) {
        Look(c, 1.0f);
        c.waitingFor("the field nodes rebuilt");
        if (c.frame - st.mark < 90 || !WorldIdle()) return false;
        Image after = LoadImageFromScreen();
        int fire = 0, life = 0, storm = 0;
        for (int y = 0; y < std::min(after.height, st.before.height); ++y)
            for (int x = 0; x < std::min(after.width, st.before.width); ++x) {
                const Color a = GetImageColor(after, x, y), b = GetImageColor(st.before, x, y);
                const int r = a.r - b.r, g = a.g - b.g, bl = a.b - b.b;
                if (abs(r) + abs(g) + abs(bl) < 40) continue;
                if (a.r > a.g + 30 && a.r > a.b + 30) ++fire;
                else if (a.g > a.r + 30 && a.g > a.b + 20) ++life;
                else if (a.b > a.g + 30 && a.r > a.g + 10) ++storm;
            }
        // The life field (the middle one, the camera's target) has no orange pixels: fire's tint does not bleed into it
        // from 11 m away, although both lie in one terrain node's reach.
        const Vector3 life3 = c.body->toWorld(At(14.0f, 0.0f, 2.5f));
        const Vector2 centre = GetWorldToScreen(life3, c.world.camera);
        const float disc = Vector2Distance(centre, GetWorldToScreen(c.body->toWorld(At(14.0f, 2.0f, 2.5f)), c.world.camera));
        int lifeOrange = 0;
        for (int y = 0; y < std::min(after.height, st.before.height); ++y)
            for (int x = 0; x < std::min(after.width, st.before.width); ++x) {
                if (Vector2Distance(centre, { (float)x, (float)y }) > disc) continue;
                const Color a = GetImageColor(after, x, y), b = GetImageColor(st.before, x, y);
                if (abs(a.r - b.r) + abs(a.g - b.g) + abs(a.b - b.b) >= 40 && a.r > a.g + 30 && a.r > a.b + 30) ++lifeOrange;
            }
        UnloadImage(after);
        UnloadImage(st.before);
        c.shot("tinted", 100.0);
        c.metric("changed orange pixels (fire)", fire, "px");
        c.metric("changed green pixels (life)", life, "px");
        c.metric("changed violet pixels (storm)", storm, "px");
        c.gt("fire tint on screen", fire, 500.0);
        c.gt("life tint on screen", life, 500.0);
        c.gt("storm tint on screen", storm, 500.0);
        c.metric("orange pixels on the life sphere", lifeOrange, "px");
        c.lt("no orange on the life sphere", lifeOrange, 1.0);
        st.mark = c.frame;
        return true;
    });
    s.step("two kinds close together", 20.0, [](ScenarioCtx& c) {
        Look(c, -1.0f);
        c.waitingFor("the view behind");
        if (c.frame - st.mark < 90 || !WorldIdle()) return false;
        c.shot("close-pair", 100.0);
        return true;
    });
}
