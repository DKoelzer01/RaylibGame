// ui/shape-picker (#3406): the build shape picker end to end in a world. Holding the picker key (Act::ShapePicker, via the
// scripted hold gFakeHeld) opens the panel; a search narrows the tiles; the focus moves and the focused tile is picked into
// buildTool.part; the panel is shown for a picture and then closed.
// The arrow keys and Esc have no Act bit (they are raw ImGui keys read inside Draw()), so this scenario drives the model
// functions they call (MoveFocus, PickFocused, Close); the key wiring in Draw() is covered by reading, not here.
#include "scenario.h"
#include "buildtool.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "playersession.h"
#include "shapepicker.h"
#include "world.h"
#include <string>

namespace {
struct State {
    int shapeCount = 0;     // tiles with no filter
    int expectedIdx = -1;   // the shape index the focused tile should pick
    int shotFrame0 = 0;     // the frame the panel was first seen open
} S;
constexpr uint64_t Bit(Act a) { return 1ull << (int)a; }
}

SCENARIO("ui/shape-picker") {
    s.tags = { "world", "ui", "visual" };
    s.world = ScenarioWorld::Sandbox;
    s.needsRender = true; // c.shot of the panel
    s.timeout = 90.0;

    s.step("settle", 30.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });

    s.step("hold the picker key in build mode", 10.0, [](ScenarioCtx& c) {
        ShapePicker::Reset();
        LocalSession().player.flyMode = false;
        // capture-only: carry some build materials so the picker has something to list
        inventory.add("oak_planks", 64);
        inventory.add("glass", 32);
        inventory.add("iron_plate", 16);
        inventory.add("stone_brick", 8);
        gScenarioInput = true; // scripted holds reach the picker as the player's
        buildTool.active = true;
        buildTool.part = (int)PartType::Cube;
        gFakeHeld |= Bit(Act::ShapePicker);
        return true;
    });

    s.step("the panel opens while held", 10.0, [](ScenarioCtx& c) {
        c.waitingFor("the picker panel to open");
        if (!ShapePicker::IsOpen()) return false;
        S.shapeCount = (int)ShapePicker::Visible().size();
        c.gt("tiles with no filter", S.shapeCount, 1);
        S.shotFrame0 = c.frame;
        return true;
    });

    s.step("search narrows, focus picks", 10.0, [](ScenarioCtx& c) {
        ShapePicker::SetSearch("pane");
        const std::vector<int> vis = ShapePicker::Visible();
        c.check("search narrows the tiles", !vis.empty() && (int)vis.size() < S.shapeCount);
        c.eq("no focus until a key moves it", ShapePicker::Focus(), -1);
        ShapePicker::MoveFocus(1);
        c.eq("focus lands on the first hit", ShapePicker::Focus(), 0);
        if (vis.empty()) return true;
        S.expectedIdx = vis[0];
        const int picked = ShapePicker::PickFocused();
        c.eq("the part picked is the buildTool part", buildTool.part, picked);
        c.check("the picked tile is a pane", std::string(ShapePicker::TileName(S.expectedIdx)).find("pane") != std::string::npos);
        const std::vector<int> rec = ShapePicker::Recent();
        c.check("the pick is recent", !rec.empty() && rec.front() == S.expectedIdx);
        return true;
    });

    s.step("picture of the panel", 10.0, [](ScenarioCtx& c) {
        c.waitingFor("a few frames of the open panel");
        if (c.frame - S.shotFrame0 < 5) return false;
        c.check("the panel is still open", ShapePicker::IsOpen());
        c.shot("panel", 100.0); // a picture to look at; no pixel check
        return true;
    });

    s.step("release the key", 10.0, [](ScenarioCtx& c) {
        gFakeHeld &= ~Bit(Act::ShapePicker); // before Close(): a held key reopens the panel every frame
        return true;
    });

    s.step("close", 10.0, [](ScenarioCtx& c) {
        // (a short hold pins the panel on release; Close() shuts a pinned panel too)
        ShapePicker::Close();
        c.check("the panel is closed", !ShapePicker::IsOpen());
        return true;
    });

    s.step("restore", 10.0, [](ScenarioCtx& c) {
        c.check("the panel stays closed", !ShapePicker::IsOpen() && !ShapePicker::IsPinned());
        buildTool.active = false;
        gScenarioInput = false;
        ShapePicker::Reset();
        return true;
    });
}
