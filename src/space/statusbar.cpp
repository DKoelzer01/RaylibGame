#include "statusbar.h"
#include "forgehud.h"
#include "gameui.h"
#include "itemicons.h"
#include "simclock.h"
#include "plantedfault.h"

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace {
struct Entry {
    std::string id, label, icon;
    Color color;
    double start = 0.0, seconds = 0.0;
};
std::vector<Entry> gEntries; // in the order they were first added: the stack's order, top to bottom
int gLastStatusRows = 0; // status rows drawn by the last StatusBar_Draw (#5861: the scenario waits on this)

// Drops the entries that ran out, and any started "after now" (the sim clock went back: a new world).
void Prune() {
    const double now = SimTime();
    gEntries.erase(std::remove_if(gEntries.begin(), gEntries.end(), [&](const Entry& e) { return now >= e.start + e.seconds || now < e.start; }),
                   gEntries.end());
}
Entry* Find(const char* id) {
    for (Entry& e : gEntries) if (e.id == id) return &e;
    return nullptr;
}
}

void StatusBar_Add(const char* id, float seconds, const char* label, Color color, const char* icon) {
    if (!id || seconds <= 0.0f) return;
    if (PlantedFault("ui-status-add-noop")) return; // (#3715) planted fault: the entry is not added
    Prune();
    Entry* e = Find(id);
    if (!e) { gEntries.push_back(Entry{}); e = &gEntries.back(); e->id = id; }
    e->label = label ? label : id;
    e->icon = icon ? icon : "";
    e->color = color;
    e->start = SimTime();
    e->seconds = seconds;
}

void StatusBar_Remove(const char* id) {
    if (!id) return;
    gEntries.erase(std::remove_if(gEntries.begin(), gEntries.end(), [&](const Entry& e) { return e.id == id; }), gEntries.end());
}

bool StatusBar_Active(const char* id) { Prune(); return id && Find(id) != nullptr; }

float StatusBar_Remaining(const char* id) {
    Prune();
    const Entry* e = id ? Find(id) : nullptr;
    if (!e) return 0.0f;
    return std::clamp((float)(1.0 - (SimTime() - e->start) / e->seconds), 0.0f, 1.0f);
}

int StatusBar_Count() { Prune(); return (int)gEntries.size(); }

void StatusBar_Clear() { gEntries.clear(); }
int StatusBar_LastStatusRows() { return gLastStatusRows; }

void StatusBar_Draw(Rectangle forgePanel, const StatusState* status) {
    Prune();
    const std::vector<StatusHudEntry> statusEntries = status ? StatusHud_List(*status) : std::vector<StatusHudEntry>{};
    gLastStatusRows = (int)statusEntries.size();
    if (gEntries.empty() && statusEntries.empty()) return;
    const float s = GameUI_HudScale();
    const int fs = std::max(10, (int)(16 * s));
    const int icon = fs + 4, barW = (int)(160 * s), barH = std::max(4, (int)(8 * s)), gap = (int)(10 * s);
    const int rowH = std::max(icon, fs) + 3 + barH, x = (int)ForgeHud_StackX(16 * s, forgePanel);
    const int rowCount = (int)gEntries.size() + (int)statusEntries.size();
    const int total = rowCount * rowH + (rowCount - 1) * gap;
    int y = (GetScreenHeight() - total) / 2; // the stack is centred on the left edge's middle
    const double now = SimTime();
    for (const Entry& e : gEntries) {
        const float left = std::clamp((float)(1.0 - (now - e.start) / e.seconds), 0.0f, 1.0f);
        int tx = x;
        if (!e.icon.empty() && ItemIcons_Has(e.icon)) {
            ItemIcons_Draw(e.icon, Rectangle{ (float)x, (float)y, (float)icon, (float)icon });
            tx += icon + (int)(4 * s);
        }
        const int ty = y + (std::max(icon, fs) - fs) / 2;
        DrawText(e.label.c_str(), tx + 1, ty + 1, fs, Fade(BLACK, 0.7f)); // the label carries the meaning, not the colour
        DrawText(e.label.c_str(), tx, ty, fs, RAYWHITE);
        const int by = y + std::max(icon, fs) + 3;
        DrawRectangle(x - 1, by - 1, barW + 2, barH + 2, Fade(BLACK, 0.6f));
        DrawRectangle(x, by, (int)(barW * left + 0.5f), barH, e.color); // drains toward the left edge
        y += rowH + gap;
    }
    for (const StatusHudEntry& e : statusEntries) {
        // Full duration per effect id, so the bar drains from the effect's own length.
        float full = 0.0f;
        if (std::string(e.id) == "burn") full = StatusTune::kBurnTime;
        else if (std::string(e.id) == "poison") full = StatusTune::kPoisonTime;
        else if (std::string(e.id) == "bleed") full = StatusTune::kBleedTime;
        else if (std::string(e.id) == "chill") full = StatusTune::kChillTime;
        else if (std::string(e.id) == "frozen") full = StatusTune::kFreezeTime;
        const float left = full > 0.0f ? std::clamp(e.seconds / full, 0.0f, 1.0f) : 0.0f;
        const int secs = std::max(1, (int)std::ceil(e.seconds)); // whole seconds, at least 1 while active
        const int box = std::max(icon, fs); // glyph square, as tall as the text row
        DrawRectangle(x, y, box, box, e.color);
        // Glyph centred in the square: distinct letter per effect, readable without colour alone.
        const int glyphFs = std::max(10, (int)(box * 0.7f));
        DrawText(e.glyph, x + (box - MeasureText(e.glyph, glyphFs)) / 2, y + (box - glyphFs) / 2, glyphFs, BLACK);
        const int tx = x + box + (int)(4 * s);
        const int ty = y + (box - fs) / 2;
        std::string text = std::string(e.label) + "  " + TextFormat("%.0f s", (double)secs);
        if (e.stacks > 0) text += TextFormat(" x%d", e.stacks);
        DrawText(text.c_str(), tx + 1, ty + 1, fs, Fade(BLACK, 0.7f)); // the label carries the meaning, not the colour
        DrawText(text.c_str(), tx, ty, fs, RAYWHITE);
        const int by = y + box + 3;
        DrawRectangle(x - 1, by - 1, barW + 2, barH + 2, Fade(BLACK, 0.6f));
        DrawRectangle(x, by, (int)(barW * left + 0.5f), barH, e.color); // drains toward the left edge
        y += rowH + gap;
    }
}

std::vector<StatusHudEntry> StatusHud_List(const StatusState& s) {
    std::vector<StatusHudEntry> out;
    if (s.burn > 0.0f) out.push_back({ "burn", "BURN", "B", s.burn, 0, ORANGE });
    if (s.poison > 0.0f) out.push_back({ "poison", "POISON", "P", s.poison, 0, LIME });
    if (s.bleed > 0.0f) out.push_back({ "bleed", "BLEED", "!", s.bleed, s.bleedStacks, RED });
    if (s.chill > 0.0f) out.push_back({ "chill", "CHILL", "*", s.chill, s.chillStacks, SKYBLUE });
    if (s.frozen > 0.0f) out.push_back({ "frozen", "FROZEN", "F", s.frozen, 0, WHITE });
    return out; // interrupted (Shock) has no duration, so no entry
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(StatusHudList, EmptyAndShockOnly) {
    EXPECT_EQ(StatusHud_List(StatusState{}).size(), 0u);
    StatusState s; s.interrupted = true;
    EXPECT_EQ(StatusHud_List(s).size(), 0u);
}
TEST(StatusHudList, AllEffectsWithStacks) {
    StatusState s; s.burn = 2.0f; s.poison = 5.0f; s.bleed = 3.0f; s.bleedStacks = 2;
    s.chill = 1.5f; s.chillStacks = 2; s.frozen = 0.5f;
    auto v = StatusHud_List(s);
    ASSERT_EQ(v.size(), 5u);
    EXPECT_STREQ(v[0].id, "burn"); EXPECT_FLOAT_EQ(v[0].seconds, 2.0f); EXPECT_EQ(v[0].stacks, 0);
    EXPECT_STREQ(v[1].id, "poison"); EXPECT_FLOAT_EQ(v[1].seconds, 5.0f); EXPECT_EQ(v[1].stacks, 0);
    EXPECT_STREQ(v[2].id, "bleed"); EXPECT_FLOAT_EQ(v[2].seconds, 3.0f); EXPECT_EQ(v[2].stacks, 2);
    EXPECT_STREQ(v[3].id, "chill"); EXPECT_FLOAT_EQ(v[3].seconds, 1.5f); EXPECT_EQ(v[3].stacks, 2);
    EXPECT_STREQ(v[4].id, "frozen"); EXPECT_FLOAT_EQ(v[4].seconds, 0.5f); EXPECT_EQ(v[4].stacks, 0);
    std::vector<const char*> glyphs;
    for (auto& e : v) glyphs.push_back(e.glyph);
    std::sort(glyphs.begin(), glyphs.end());
    EXPECT_EQ(std::unique(glyphs.begin(), glyphs.end()) - glyphs.begin(), 5);
}
TEST(StatusHudList, ExpiredTimersDropped) {
    StatusState s; s.burn = 0.0f; s.bleed = 0.0f; s.bleedStacks = 3; s.poison = 1.0f;
    auto v = StatusHud_List(s);
    ASSERT_EQ(v.size(), 1u);
    EXPECT_STREQ(v[0].id, "poison");
}

TEST(PlantedFault, StatusBarAddNoopUnderPlant) {
    StatusBar_Clear();
    StatusBar_Add("pf", 2.0f, "T", Color{ 255, 200, 0, 255 });
    EXPECT_EQ(StatusBar_Count(), 1);
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_PLANT", "ui-status-add-noop");
#else
    ASSERT_EQ(setenv("RAYLIBGAME_PLANT", "ui-status-add-noop", 1), 0);
#endif
    StatusBar_Clear();
    StatusBar_Add("pf", 2.0f, "T", Color{ 255, 200, 0, 255 });
    EXPECT_EQ(StatusBar_Count(), 0);
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_PLANT", "");
#else
    unsetenv("RAYLIBGAME_PLANT");
#endif
    StatusBar_Clear();
    StatusBar_Add("pf", 2.0f, "T", Color{ 255, 200, 0, 255 });
    EXPECT_EQ(StatusBar_Count(), 1);
    StatusBar_Clear();
}
#endif
