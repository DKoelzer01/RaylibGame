// THROWAWAY spike S6 (#2589, spell phase 1 spikes; #2578, Noita-style spell grammar). Never merged.
// A node canvas on Dear ImGui (ImDrawList + InvisibleButton) in a headless context, events injected.
#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
#include "imgui.h"
#include <cmath>
#include <cstdio>
#include <string>

namespace {
struct S6Canvas {
    ImVec2 pan{0, 0};
    ImVec2 nodePos[10];
    int nodeValue = 5;          // node 2's DragInt
    bool wireSelected = false;
    int pinClicks = 0, lastPin = -1;
    int nodeDrags = 0;          // frames a node button was dragged
    int rightClickedBg = 0;
    ImVec2 winPos{-1, -1};
    ImVec2 dragMin, dragMax;    // node 2's DragInt rect (screen)
    ImVec2 p0, p1, p2, p3;      // the wire
    ImVec2 nodeScreen[10];
    static constexpr ImVec2 kSize{100, 90};
    S6Canvas() { for (int i = 0; i < 10; ++i) nodePos[i] = ImVec2(20.0f + (i % 5) * 130.0f, 20.0f + (i / 5) * 120.0f); }
    ImVec2 Bez(float t) const {
        const float u = 1 - t;
        return ImVec2(u*u*u*p0.x + 3*u*u*t*p1.x + 3*u*t*t*p2.x + t*t*t*p3.x, u*u*u*p0.y + 3*u*u*t*p1.y + 3*u*t*t*p2.y + t*t*t*p3.y);
    }
    float WireDist(ImVec2 m) const { // sampled distance to the bezier (own code: ImBezierCubicClosestPoint is internal)
        float best = 1e9f;
        for (int k = 0; k <= 48; ++k) { const ImVec2 q = Bez(k / 48.0f); best = std::min(best, std::hypot(q.x - m.x, q.y - m.y)); }
        return best;
    }
    void Submit() {
        ImGui::SetNextWindowPos(ImVec2(0, 0), ImGuiCond_FirstUseEver);
        ImGui::SetNextWindowSize(ImVec2(700, 500), ImGuiCond_FirstUseEver);
        ImGui::Begin("canvas", nullptr, ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoScrollWithMouse);
        winPos = ImGui::GetWindowPos();
        ImDrawList* dl = ImGui::GetWindowDrawList();
        const ImVec2 org = ImGui::GetCursorScreenPos();
        ImGuiIO& io = ImGui::GetIO();
        // background: pans on a left or middle drag (right mouse is left to the game), picks the wire on a click
        ImGui::SetNextItemAllowOverlap();
        ImGui::InvisibleButton("bg", ImVec2(684, 484), ImGuiButtonFlags_MouseButtonLeft | ImGuiButtonFlags_MouseButtonMiddle);
        if (ImGui::IsItemActive() && ImGui::IsMouseDragging(ImGuiMouseButton_Left, 0.0f)) { pan.x += io.MouseDelta.x; pan.y += io.MouseDelta.y; }
        if (ImGui::IsItemClicked(ImGuiMouseButton_Left)) wireSelected = WireDist(io.MousePos) < 6.0f;
        if (ImGui::IsItemHovered() && ImGui::IsMouseClicked(ImGuiMouseButton_Right)) ++rightClickedBg;
        const ImVec2 base(org.x + pan.x, org.y + pan.y);
        for (int i = 0; i < 10; ++i) nodeScreen[i] = ImVec2(base.x + nodePos[i].x, base.y + nodePos[i].y);
        p0 = ImVec2(nodeScreen[0].x + kSize.x, nodeScreen[0].y + 25);
        p3 = ImVec2(nodeScreen[6].x, nodeScreen[6].y + 25);
        p1 = ImVec2(p0.x + 50, p0.y); p2 = ImVec2(p3.x - 50, p3.y);
        dl->AddBezierCubic(p0, p1, p2, p3, wireSelected ? IM_COL32(255, 220, 80, 255) : IM_COL32(200, 200, 200, 255), 3.0f);
        for (int i = 0; i < 10; ++i) {
            const ImVec2 a = nodeScreen[i], b(a.x + kSize.x, a.y + kSize.y);
            dl->AddRectFilled(a, b, IM_COL32(50, 50, 60, 255), 4.0f);
            dl->AddText(ImVec2(a.x + 6, a.y + 4), IM_COL32_WHITE, ("Node " + std::to_string(i)).c_str());
            ImGui::SetCursorScreenPos(a);
            ImGui::SetNextItemAllowOverlap();
            ImGui::InvisibleButton(("node" + std::to_string(i)).c_str(), kSize);
            if (ImGui::IsItemActive() && ImGui::IsMouseDragging(ImGuiMouseButton_Left, 0.0f)) { nodePos[i].x += io.MouseDelta.x; nodePos[i].y += io.MouseDelta.y; ++nodeDrags; }
            for (int pin = 0; pin < 2; ++pin) { // 0 = input (left), 1 = output (right)
                const ImVec2 c(pin ? b.x : a.x, a.y + 25);
                dl->AddCircleFilled(c, 5.0f, IM_COL32(120, 200, 120, 255));
                ImGui::SetCursorScreenPos(ImVec2(c.x - 7, c.y - 7));
                ImGui::InvisibleButton(("pin" + std::to_string(i * 2 + pin)).c_str(), ImVec2(14, 14));
                if (ImGui::IsItemClicked(ImGuiMouseButton_Left)) { ++pinClicks; lastPin = i * 2 + pin; }
            }
            if (i == 2) {
                ImGui::SetCursorScreenPos(ImVec2(a.x + 8, a.y + 50));
                ImGui::SetNextItemWidth(84.0f);
                ImGui::DragInt("##val", &nodeValue, 1.0f, 0, 1000);
                dragMin = ImGui::GetItemRectMin(); dragMax = ImGui::GetItemRectMax();
            }
        }
        ImGui::End();
    }
};

struct S6Rig {
    ImGuiContext* prev; ImGuiContext* ctx; ImGuiIO* io; S6Canvas c;
    S6Rig() {
        prev = ImGui::GetCurrentContext(); ctx = ImGui::CreateContext(); ImGui::SetCurrentContext(ctx);
        io = &ImGui::GetIO();
        io->DisplaySize = ImVec2(800, 600); io->DeltaTime = 1.0f / 60.0f; io->IniFilename = nullptr;
        io->BackendFlags |= ImGuiBackendFlags_RendererHasTextures;
        io->Fonts->AddFontDefault();
    }
    ~S6Rig() { ImGui::DestroyContext(ctx); ImGui::SetCurrentContext(prev); }
    void Frame(float x, float y, bool l = false, bool r = false, bool ctrl = false) {
        io->AddMousePosEvent(x, y); io->AddMouseButtonEvent(0, l); io->AddMouseButtonEvent(1, r);
        io->AddKeyEvent(ImGuiMod_Ctrl, ctrl);
        ImGui::NewFrame(); c.Submit(); ImGui::Render();
    }
    void Settle(float x, float y) { Frame(x, y); Frame(x, y); }
    void Drag(float x, float y, float dx, float dy, int steps = 10) {
        Settle(x, y); Frame(x, y, true);
        for (int k = 1; k <= steps; ++k) Frame(x + dx * k / steps, y + dy * k / steps, true);
        Frame(x + dx, y + dy, false); Frame(x + dx, y + dy, false);
    }
};
}

TEST(SpikeS6, DragNodeMovesItAndPanMovesAll) {
    S6Rig r;
    r.Settle(10, 10); // build the layout
    const ImVec2 n3 = r.c.nodePos[3], n4 = r.c.nodePos[4];
    const ImVec2 mid(r.c.nodeScreen[3].x + 40, r.c.nodeScreen[3].y + 60); // away from the pins
    r.Drag(mid.x, mid.y, 50, 30);
    EXPECT_NEAR(r.c.nodePos[3].x - n3.x, 50, 1.0f);
    EXPECT_NEAR(r.c.nodePos[3].y - n3.y, 30, 1.0f);
    EXPECT_FLOAT_EQ(r.c.nodePos[4].x, n4.x) << "only the dragged node moves";
    EXPECT_FLOAT_EQ(r.c.pan.x, 0.0f) << "a node drag does not pan";
    EXPECT_NEAR(r.c.winPos.x, 0.0f, 0.01f) << "the window did not move";
    // empty space pans: (680, 400) is canvas background below the nodes (rows end at 20+120+90=230+8)
    r.Drag(660, 420, -40, -25);
    EXPECT_NEAR(r.c.pan.x, -40, 1.0f);
    EXPECT_NEAR(r.c.pan.y, -25, 1.0f);
    EXPECT_NEAR(r.c.winPos.x, 0.0f, 0.01f) << "the pan does not move the window";
    EXPECT_NEAR(r.c.nodeScreen[3].x, 8 + 20 + 3 * 130 + 50 - 40, 1.5f) << "node drawn at its pan offset";
}

TEST(SpikeS6, WireAndPinHits) {
    S6Rig r;
    r.Settle(10, 10);
    const ImVec2 m = r.c.Bez(0.5f);
    EXPECT_LT(r.c.WireDist(m), 0.01f);
    EXPECT_GT(r.c.WireDist(ImVec2(m.x + 30, m.y)), 6.0f);
    r.Settle(m.x, m.y); r.Frame(m.x, m.y, true); r.Frame(m.x, m.y, false); r.Frame(m.x, m.y, false);
    EXPECT_TRUE(r.c.wireSelected) << "a click on the wire selects it";
    r.Settle(660, 420); r.Frame(660, 420, true); r.Frame(660, 420, false); r.Frame(660, 420, false);
    EXPECT_FALSE(r.c.wireSelected) << "a click on empty space deselects";
    // pins: output pin of node 0 and input pin of node 6, clicked (the pin sits over the node button: both overlap)
    const int nodeDragsBefore = r.c.nodeDrags;
    const ImVec2 po = r.c.p0, pi = r.c.p3;
    r.Settle(po.x, po.y); r.Frame(po.x, po.y, true); r.Frame(po.x, po.y, false); r.Frame(po.x, po.y, false);
    EXPECT_EQ(r.c.lastPin, 1) << "node 0 output pin";
    r.Settle(pi.x, pi.y); r.Frame(pi.x, pi.y, true); r.Frame(pi.x, pi.y, false); r.Frame(pi.x, pi.y, false);
    EXPECT_EQ(r.c.lastPin, 12) << "node 6 input pin";
    EXPECT_EQ(r.c.pinClicks, 2);
    EXPECT_EQ(r.c.nodeDrags, nodeDragsBefore) << "a pin click does not drag the node under it";
}

TEST(SpikeS6, DragIntChangesAndDoesNotMoveTheNode) {
    S6Rig r;
    r.Settle(10, 10);
    const ImVec2 n2 = r.c.nodePos[2];
    const int v0 = r.c.nodeValue;
    const ImVec2 c((r.c.dragMin.x + r.c.dragMax.x) * 0.5f, (r.c.dragMin.y + r.c.dragMax.y) * 0.5f);
    r.Drag(c.x, c.y, 30, 0);
    EXPECT_GT(r.c.nodeValue, v0) << "DragInt took the drag: " << v0 << " -> " << r.c.nodeValue;
    EXPECT_FLOAT_EQ(r.c.nodePos[2].x, n2.x);
    EXPECT_FLOAT_EQ(r.c.nodePos[2].y, n2.y);
    EXPECT_FLOAT_EQ(r.c.pan.x, 0.0f);
    // and a drag on the node body (outside the DragInt) still moves it
    r.Drag(r.c.nodeScreen[2].x + 40, r.c.nodeScreen[2].y + 80, 20, 0);
    EXPECT_NEAR(r.c.nodePos[2].x - n2.x, 20, 1.0f);
}

TEST(SpikeS6, MouseCaptureOverAndOutsideTheCanvas) {
    S6Rig r;
    r.Settle(10, 10);
    r.Settle(300, 300);
    EXPECT_TRUE(r.io->WantCaptureMouse) << "over the canvas window";
    r.Settle(760, 560);
    EXPECT_FALSE(r.io->WantCaptureMouse) << "outside any window";
    // press OUTSIDE (the game's look/dig click), drag into the canvas: ImGui must not take it
    r.Settle(760, 560); r.Frame(760, 560, true); r.Frame(300, 300, true); r.Frame(300, 300, true);
    EXPECT_FALSE(r.io->WantCaptureMouse) << "a press that began outside stays the game's, even over the canvas";
    r.Frame(300, 300, false); r.Frame(300, 300, false);
}

// The key table (report): printed lines start with "S6TABLE". Each key gets a fresh rig in the same state.
TEST(SpikeS6, KeyCaptureTable) {
    struct K { const char* name; ImGuiKey key; char ch; };
    const K keys[] = {{"Tab", ImGuiKey_Tab, 0}, {"E", ImGuiKey_E, 'e'}, {"Delete", ImGuiKey_Delete, 0}};
    struct Pos { float x, y; bool held; };
    auto probe = [&](const char* state, auto setup) {
        for (const K& k : keys) {
            S6Rig r; r.Settle(10, 10);
            const Pos p = setup(r);
            r.io->AddKeyEvent(k.key, true); if (k.ch) r.io->AddInputCharacter(k.ch);
            r.Frame(p.x, p.y, p.held);
            const bool wk = r.io->WantCaptureKeyboard, wt = r.io->WantTextInput, pr = ImGui::IsKeyPressed(k.key, false);
            r.Frame(p.x, p.y, p.held); // next frame: does the key start something (Tab -> text field)?
            const bool wt2 = r.io->WantTextInput;
            std::printf("S6TABLE state=%-22s key=%-6s WantCaptureKeyboard=%d WantTextInput=%d IsKeyPressed=%d  WantTextInputNextFrame=%d\n", state, k.name, wk, wt, pr, wt2);
        }
    };
    probe("hover canvas, idle", [](S6Rig& r) { r.Settle(300, 300); return Pos{300, 300, false}; });
    probe("node drag in progress", [](S6Rig& r) {
        const ImVec2 m(r.c.nodeScreen[3].x + 40, r.c.nodeScreen[3].y + 60);
        r.Settle(m.x, m.y); r.Frame(m.x, m.y, true); r.Frame(m.x + 5, m.y, true); return Pos{m.x + 5, m.y, true}; });
    probe("DragInt text field", [](S6Rig& r) {
        const ImVec2 c((r.c.dragMin.x + r.c.dragMax.x) * 0.5f, (r.c.dragMin.y + r.c.dragMax.y) * 0.5f);
        r.Settle(c.x, c.y); r.Frame(c.x, c.y, false, false, true); r.Frame(c.x, c.y, true, false, true);
        r.Frame(c.x, c.y, false, false, true); r.Frame(c.x, c.y, false); r.Frame(c.x, c.y, false);
        EXPECT_TRUE(r.io->WantTextInput) << "ctrl+click opens the DragInt's text field";
        return Pos{c.x, c.y, false}; });
    { // right mouse
      S6Rig r; r.Settle(300, 300);
      r.Frame(300, 300, false, true);
      std::printf("S6TABLE right-mouse over canvas: WantCaptureMouse=%d IsMouseClicked(1)=%d rightClickedBg=%d (bg button has no right flag, but IsItemClicked sees it)\n",
                  r.io->WantCaptureMouse, ImGui::IsMouseClicked(1), r.c.rightClickedBg);
      r.Frame(300, 300); r.Settle(760, 560); r.Frame(760, 560, false, true);
      std::printf("S6TABLE right-mouse outside: WantCaptureMouse=%d\n", r.io->WantCaptureMouse);
      r.Frame(760, 560); }
    SUCCEED();
}
#endif
