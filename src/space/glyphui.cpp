#include "glyphui.h"

#include <algorithm>

#include <imgui.h>

#include "gameui.h"         // GameUI_Toast, GameUI_Scale
#include "glyphdraw.h"      // GlyphRecorder, kGlyphDrawKeyDefault
#include "glyphritual.h"    // Ritual_StartFromGlyph
#include "magic.h"          // Magic_Enabled
#include "net.h"            // gNetRole
#include "netclient.h"      // NetClient_CastGlyph
#include "playerinput.h"    // PlayerInput_TextFocus, PlayerInput_KeyName
#include "playersession.h"  // LocalSession
#include "plots.h"
#include "ritual.h"         // Ritual_NearSite
#include "world.h"

bool GlyphCompose_Add(GlyphReading& g, const std::string& entry, int tier, std::string& why) {
    why.clear();
    const auto in = [&entry](const std::vector<std::string>& v) { return std::find(v.begin(), v.end(), entry) != v.end(); };
    if (in(SigilSigns())) g.sigil = entry;
    else if (in(VerbSigns())) {
        if (g.verb.empty() && (int)g.modifiers.size() >= tier) { why = "no ring left for a verb"; return false; }
        g.verb = entry;
    } else if (in(ModifierSigns())) {
        // From T2 the first ring is kept for the verb, which the circle needs.
        const int verbRing = (tier >= 2 || !g.verb.empty()) ? 1 : 0;
        if (verbRing + (int)g.modifiers.size() >= tier) { why = "no ring left for another modifier"; return false; }
        g.modifiers.push_back(entry);
    } else { why = "unknown sign"; return false; }
    g.precision = kGlyphQuickPickPrecision; // a quick-picked glyph counts as average (ruling 2026-12-11)
    g.ok = !g.sigil.empty();
    g.problem = g.ok ? "" : "pick a sigil for the centre";
    return true;
}

namespace {
    bool gOpen = false;
    Scene* gWorld = nullptr;
    GlyphRecorder gRecorder;
    GlyphReading gPicked;   // the quick-pick composition
    std::string gStatus;    // the last refusal
    Rectangle gCanvasRect{}, gWindowRect{}; // as last drawn

    bool AtCircle() {
        return player.nearest && player.nearest->plots &&
               !Ritual_NearSite(*player.nearest->plots, player.nearest->toLocalD(player.position)).empty();
    }

    bool gAwaiting = false; // (#5443) a joined client's cast is with the server

    void Refused(const std::string& why) {
        gStatus = why;
        if (!why.empty()) GameUI_Toast(why.c_str());
    }

    // r: what this process reads in the cast. A joined client (#5443) sends m instead and the server reads it the same way.
    void Cast(const GlyphReading& r, const MsgGlyphCast& m) {
        if (gNetRole == NetRole::Client && gNetClient) {
            if (m.strokes.empty() && m.picks.empty()) Refused(r.problem);
            else if (!NetClient_CastGlyph(*gNetClient, m)) Refused("your last glyph is still being read");
            else { gAwaiting = true; gStatus = "The glyph is being read..."; }
            return;
        }
        std::string why;
        if (Ritual_StartFromGlyph(*gWorld, r, kGlyphCircleTier, why)) { GlyphUI_Close(); return; }
        Refused(why);
    }

    // Both read the quantised drawing, so the host's cast and a joined player's are judged alike.
    void CastDrawing() {
        const std::vector<NetGlyphStroke> q = Glyph_Quantise(gRecorder.Strokes());
        Cast(ReadGlyphWire(q, kGlyphCircleTier), MsgGlyphCast{ q, {} });
    }

    void CastPicks() {
        MsgGlyphCast m;
        if (!gPicked.sigil.empty()) m.picks.push_back(Glyph_SignCode(gPicked.sigil));
        if (!gPicked.verb.empty()) m.picks.push_back(Glyph_SignCode(gPicked.verb));
        for (const std::string& s : gPicked.modifiers) m.picks.push_back(Glyph_SignCode(s));
        Cast(m.picks.empty() ? GlyphReading{ false, "pick a sigil for the centre" } : gPicked, m);
    }

    void DrawCanvas(float size) {
        const ImVec2 origin = ImGui::GetCursorScreenPos();
        gCanvasRect = { origin.x, origin.y, size, size };
        ImGui::InvisibleButton("##glyphcanvas", ImVec2(size, size));
        const ImVec2 mouse = ImGui::GetIO().MousePos;
        if (ImGui::IsItemActivated()) gRecorder.Begin();
        if (ImGui::IsItemActive()) gRecorder.AddPoint({ mouse.x - origin.x, mouse.y - origin.y });
        if (ImGui::IsItemDeactivated()) gRecorder.End();
        ImDrawList* dl = ImGui::GetWindowDrawList();
        dl->AddRect(origin, ImVec2(origin.x + size, origin.y + size), IM_COL32(150, 160, 190, 160));
        const auto line = [&](const Stroke& s) {
            for (size_t i = 1; i < s.size(); ++i)
                dl->AddLine(ImVec2(origin.x + s[i - 1].x, origin.y + s[i - 1].y), ImVec2(origin.x + s[i].x, origin.y + s[i].y),
                            IM_COL32(235, 225, 160, 255), 3.0f);
        };
        for (const Stroke& s : gRecorder.Strokes()) line(s);
        line(gRecorder.Current());
    }
}

bool GlyphUI_IsOpen() { return gOpen; }

void GlyphUI_Close() {
    gOpen = false;
    gRecorder = GlyphRecorder{};
    gPicked = GlyphReading{};
    gStatus.clear();
}

void GlyphUI_Update(Scene& world, bool playable) {
    gWorld = &world;
    if (gAwaiting && gNetClient && !gNetClient->glyphPending) { // (#5443) the server's answer: done closes, a refusal shows
        gAwaiting = false;
        if (gNetClient->lastGlyph.done) GlyphUI_Close();
        else Refused(gNetClient->lastGlyph.text);
    }
    if (!playable || !Magic_Enabled()) { if (gOpen) GlyphUI_Close(); return; }
    if (PlayerInput_TextFocus() || !IsKeyPressed(kGlyphDrawKeyDefault)) return;
    if (gOpen) GlyphUI_Close();
    else if (AtCircle()) gOpen = true;
    else GameUI_Toast("Stand at a transmutation circle or a shrine to draw a glyph");
}

void GlyphUI_Draw() {
    if (!gOpen) return;
    const float s = GameUI_Scale();
    const ImVec2 d = ImGui::GetIO().DisplaySize;
    ImGui::SetNextWindowPos(ImVec2(d.x * 0.5f, d.y * 0.5f), ImGuiCond_Always, ImVec2(0.5f, 0.5f));
    if (ImGui::Begin("Glyph", &gOpen, ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoCollapse)) {
        ImGui::BeginGroup();
        ImGui::TextUnformatted("Draw a ring, a sigil at its centre, then the verb");
        DrawCanvas(std::min(420.0f * s, d.y * 0.6f));
        if (ImGui::Button("Cast drawing")) CastDrawing();
        ImGui::SameLine();
        if (ImGui::Button("Clear")) { gRecorder = GlyphRecorder{}; gStatus.clear(); }
        ImGui::EndGroup();
        ImGui::SameLine();
        ImGui::BeginGroup();
        ImGui::TextUnformatted("Quick pick");
        ImGui::BeginChild("##glyphpicks", ImVec2(180.0f * s, std::min(360.0f * s, d.y * 0.5f)), true);
        for (const std::string& e : Glyphs_Unlocked(LocalSession().magic, kGlyphCircleTier)) {
            const bool on = e == gPicked.sigil || e == gPicked.verb ||
                            std::find(gPicked.modifiers.begin(), gPicked.modifiers.end(), e) != gPicked.modifiers.end();
            if (ImGui::Selectable(e.c_str(), on) && GlyphCompose_Add(gPicked, e, kGlyphCircleTier, gStatus)) gStatus.clear();
        }
        ImGui::EndChild();
        std::string rings = gPicked.verb;
        for (const std::string& m : gPicked.modifiers) rings += " " + m;
        ImGui::Text("Sigil: %s", gPicked.sigil.empty() ? "-" : gPicked.sigil.c_str());
        ImGui::Text("Rings: %s", rings.empty() ? "-" : rings.c_str());
        if (ImGui::Button("Cast picks")) CastPicks();
        ImGui::SameLine();
        if (ImGui::Button("Reset")) { gPicked = GlyphReading{}; gStatus.clear(); }
        ImGui::EndGroup();
        if (!gStatus.empty()) ImGui::TextUnformatted(gStatus.c_str());
        ImGui::TextDisabled("%s or Esc closes", PlayerInput_KeyName(kGlyphDrawKeyDefault));
        const ImVec2 wp = ImGui::GetWindowPos(), ws = ImGui::GetWindowSize();
        gWindowRect = { wp.x, wp.y, ws.x, ws.y };
    }
    ImGui::End();
    if (!gOpen) GlyphUI_Close(); // the title bar's close button
}

void GlyphUI_TestOpen() { gOpen = true; }
Rectangle GlyphUI_TestCanvas() { return gCanvasRect; }
Rectangle GlyphUI_TestWindow() { return gWindowRect; }
void GlyphUI_TestStroke(const Stroke& s) {
    gRecorder.Begin();
    for (const Vector2& p : s) gRecorder.AddPoint(p);
    gRecorder.End();
}
bool GlyphUI_TestPick(const std::string& entry) {
    if (!GlyphCompose_Add(gPicked, entry, kGlyphCircleTier, gStatus)) return false;
    gStatus.clear();
    return true;
}
void GlyphUI_TestCastDrawing() { CastDrawing(); }

#ifdef RAYLIBGAME_UNIT_TESTS

#include <gtest/gtest.h>
#include "tome.h" // Tome_Load: the essence reagents rituals.txt names

TEST(GlyphUI, ComposeKeepsTheTierRingCap) {
    GlyphReading g;
    std::string why;
    EXPECT_TRUE(GlyphCompose_Add(g, "range", 2, why));
    EXPECT_FALSE(g.ok) << "no sigil yet";
    EXPECT_FALSE(GlyphCompose_Add(g, "strength", 2, why)) << "the other ring is the verb's";
    EXPECT_TRUE(GlyphCompose_Add(g, "push", 2, why)) << why;
    EXPECT_TRUE(GlyphCompose_Add(g, "mend", 2, why)) << "a second verb replaces the first";
    EXPECT_TRUE(GlyphCompose_Add(g, "fire", 2, why)) << why;
    EXPECT_TRUE(g.ok);
    EXPECT_EQ(g.sigil, "fire");
    EXPECT_EQ(g.verb, "mend");
    EXPECT_EQ(g.modifiers, std::vector<std::string>{ "range" });
    EXPECT_FLOAT_EQ(g.precision, 0.5f);
    EXPECT_FALSE(GlyphCompose_Add(g, "nonsense", 2, why));
}

// Every shipped ritual can be asked for from the quick-pick panel (counted: the two in rituals.txt).
TEST(GlyphUI, QuickPickReachesEveryShippedRitual) {
    ASSERT_TRUE(Tome_Load());
    ASSERT_TRUE(Ritual_Load());
    int reached = 0;
    for (const RitualDef& d : Ritual_All()) {
        GlyphReading g;
        std::string why;
        GlyphRitual bound;
        if (GlyphCompose_Add(g, d.aspect, kGlyphCircleTier, why) && GlyphCompose_Add(g, d.verb, kGlyphCircleTier, why) &&
            BindRitual(g, kGlyphCircleTier, bound, why) && bound.sigil == d.aspect && bound.effect == d.verb) ++reached;
    }
    EXPECT_EQ(Ritual_All().size(), 2u);
    EXPECT_EQ(reached, 2);
    std::string err;
    Ritual_LoadText("", err); // Ritual.Declarations expects an empty table
}

#endif // RAYLIBGAME_UNIT_TESTS
