#include "loadcancel.h"
#include "utils/logger.h"
#include "raylib.h"
#include <algorithm>
#include <cstring>
#include <deque>

namespace {
// The menus' colours (menus.cpp), so the dialog reads as part of them.
const Color kPanel = { 18, 24, 34, 255 }, kButton = { 44, 58, 80, 255 }, kHover = { 70, 96, 132, 255 }, kText = { 230, 236, 245, 255 };
bool open = false;
std::deque<LoadCancelInput> injected; // test inputs, one a frame
int opens = 0, confirms = 0, shown = 0;

float Scale() { return std::max(1.0f, GetScreenHeight() / 1080.0f); }

// A button: true when clicked this frame (released over it, as the menus' buttons), or when a test clicks it.
bool Button(Rectangle r, const char* label, bool testClick) {
    const bool hover = CheckCollisionPointRec(GetMousePosition(), r);
    DrawRectangleRounded(r, 0.18f, 6, hover ? kHover : kButton);
    if (hover) DrawRectangleRoundedLinesEx(r, 0.18f, 6, 2.0f, Fade(SKYBLUE, 0.8f));
    const int fs = (int)(r.height * 0.45f);
    DrawText(label, (int)(r.x + (r.width - MeasureText(label, fs)) * 0.5f), (int)(r.y + (r.height - fs) * 0.5f), fs, kText);
    return testClick || (hover && IsMouseButtonReleased(MOUSE_BUTTON_LEFT));
}

const char* Question(LoadCancelKind k) {
    return k == LoadCancelKind::Join ? "Stop joining?" : k == LoadCancelKind::Host ? "Stop hosting?" : "Stop loading?";
}
const char* Detail(LoadCancelKind k) {
    return k == LoadCancelKind::Join   ? "You go back to the Join page."
         : k == LoadCancelKind::Host   ? "The server stops; you go back to the Host page."
                                       : "You go back to the main menu. Nothing is saved.";
}
}

bool LoadCancel_DialogOpen() { return open; }
void LoadCancel_Reset() { open = false; shown = 0; }
int LoadCancel_FramesShown() { return shown; }
void LoadCancel_Inject(LoadCancelInput in) { injected.push_back(in); }
void LoadCancel_Counts(int& opened, int& confirmed) { opened = opens; confirmed = confirms; }

bool LoadCancel_OffersBake(const char* what) {
    return what != nullptr && strncmp(what, "Shaping", 7) == 0;
}

bool LoadCancel_Frame(LoadCancelKind kind) {
    ++shown;
    const LoadCancelInput in = injected.empty() ? LoadCancelInput::None : injected.front();
    if (!injected.empty()) injected.pop_front();
    const bool esc = IsKeyPressed(KEY_ESCAPE) || in == LoadCancelInput::Esc;
    const bool enter = IsKeyPressed(KEY_ENTER) || IsKeyPressed(KEY_KP_ENTER) || in == LoadCancelInput::Enter;
    const float s = Scale();
    const int sw = GetScreenWidth(), sh = GetScreenHeight();
    if (!open) {
        // Under the progress bar (the waiting screens draw theirs at the middle of the screen).
        const Rectangle b = { (sw - 180.0f * s) * 0.5f, sh * 0.5f + 70.0f * s, 180.0f * s, 44.0f * s };
        if (Button(b, "Cancel", in == LoadCancelInput::ClickCancel) || esc) {
            open = true; ++opens;
            LOG_INFO("Menu", "cancel: the \"%s\" dialog opened\n", Question(kind));
        }
        return false;
    }
    DrawRectangle(0, 0, sw, sh, Fade(BLACK, 0.55f));
    const float pw = 560.0f * s, ph = 220.0f * s, px = (sw - pw) * 0.5f, py = (sh - ph) * 0.5f;
    DrawRectangleRounded({ px, py, pw, ph }, 0.08f, 8, kPanel);
    const char* q = Question(kind);
    const char* d = Detail(kind);
    const int fq = (int)(34 * s), fd = (int)(20 * s);
    DrawText(q, (int)(px + (pw - MeasureText(q, fq)) * 0.5f), (int)(py + 28 * s), fq, kText);
    DrawText(d, (int)(px + (pw - MeasureText(d, fd)) * 0.5f), (int)(py + 78 * s), fd, Fade(kText, 0.75f));
    const float bw = 220.0f * s, bh = 50.0f * s, by = py + ph - bh - 28.0f * s;
    const bool yes = Button({ px + pw * 0.5f - bw - 12.0f * s, by, bw, bh }, "Yes, stop", in == LoadCancelInput::ClickYes);
    const bool keep = Button({ px + pw * 0.5f + 12.0f * s, by, bw, bh }, "Keep waiting", in == LoadCancelInput::ClickKeep);
    DrawText("Enter: stop    Esc: keep waiting", (int)(px + (pw - MeasureText("Enter: stop    Esc: keep waiting", (int)(16 * s))) * 0.5f),
             (int)(py + ph + 10 * s), (int)(16 * s), Fade(kText, 0.6f));
    if (yes || enter) {
        open = false; ++confirms;
        LOG_INFO("Menu", "cancel: confirmed (%s)\n", q);
        return true;
    }
    if (keep || esc) { open = false; LOG_INFO("Menu", "cancel: kept waiting\n"); }
    return false;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#2279): the bake offers cancel, a cache read does not ----
#include <gtest/gtest.h>

TEST(LoadCancel, TheBakeOffersCancelButTheCacheReadDoesNot) {
    EXPECT_TRUE(LoadCancel_OffersBake("Shaping the world (erosion)"));
    EXPECT_FALSE(LoadCancel_OffersBake("Loading the world's terrain"));
    EXPECT_FALSE(LoadCancel_OffersBake(nullptr));
}
#endif
