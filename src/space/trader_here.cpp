#include "trader_here.h"
#include <string>
#include <cmath>
#include <limits>

std::string TraderHere_TimeText(double daySeconds, double dayLength) {
    if (!std::isfinite(daySeconds) || !std::isfinite(dayLength) || dayLength <= 0.0) return "day 1";
    double ratio = daySeconds / dayLength;
    if (!std::isfinite(ratio) || ratio < 0.0 || ratio > 1e9) return "day 1"; // the cast below is only defined in this range
    double whole = std::floor(ratio);
    long long day = static_cast<long long>(whole) + 1;
    double h = (ratio - whole) * 24.0;
    const char* phase = "night";
    if (h >= 5 && h < 11) phase = "morning";
    else if (h >= 11 && h < 14) phase = "noon";
    else if (h >= 14 && h < 18) phase = "afternoon";
    else if (h >= 18 && h < 21) phase = "evening";
    return "day " + std::to_string(day) + ", " + phase;
}

namespace {
// Sanitise one part for the TRUSTED prompt block: printable ASCII only, one space per dropped byte,
// guillemets removed, runs of ' ' collapsed and trimmed, ASCII letters lowercased, cut to 40 bytes
// on a UTF-8 character boundary.
std::string CleanPart(const std::string& in) {
    // (a) pass 1: every byte outside printable ASCII becomes ONE space (deleting would join
    // bytes that were not adjacent).
    std::string s;
    s.reserve(in.size());
    for (size_t i = 0; i < in.size(); ++i) {
        unsigned char c = static_cast<unsigned char>(in[i]);
        if (c >= 0x20 && c != 0x7F) s.push_back(static_cast<char>(c));
        else s.push_back(' ');
    }
    // (b) pass 2: remove U+00AB/U+00BB (the « » guillemets, 0xC2 0xAB / 0xC2 0xBB in UTF-8);
    // repeat a full scan until one pass changes nothing.
    for (;;) {
        bool changed = false;
        std::string t;
        t.reserve(s.size());
        for (size_t i = 0; i < s.size(); ++i) {
            unsigned char c = static_cast<unsigned char>(s[i]);
            if (c == 0xC2 && i + 1 < s.size()
                && (static_cast<unsigned char>(s[i + 1]) == 0xAB
                    || static_cast<unsigned char>(s[i + 1]) == 0xBB)) {
                t.push_back(' ');
                ++i;
                changed = true;
            } else {
                t.push_back(s[i]);
            }
        }
        s.swap(t);
        if (!changed) break;
    }
    // (c) collapse runs of ' ' to one and trim both ends.
    std::string o;
    o.reserve(s.size());
    bool pendingSpace = false;
    for (size_t i = 0; i < s.size(); ++i) {
        if (s[i] == ' ') { pendingSpace = true; continue; }
        if (pendingSpace && !o.empty()) o.push_back(' ');
        pendingSpace = false;
        o.push_back(s[i]);
    }
    // (d) lowercase ASCII letters only.
    for (size_t i = 0; i < o.size(); ++i) {
        unsigned char c = static_cast<unsigned char>(o[i]);
        if (c >= 'A' && c <= 'Z') o[i] = static_cast<char>(c + 32);
    }
    // (e) cut to 40 bytes, backing the cut up to a UTF-8 character boundary.
    if (o.size() > 40) {
        size_t cut = 40;
        while (cut > 0 && ((static_cast<unsigned char>(o[cut]) & 0xC0) == 0x80)) --cut;
        o.erase(cut);
        if (!o.empty() && o.back() == ' ') o.pop_back();
    }
    return o;
}
}

std::string TraderHere_PlaceText(const std::string& biomeName, const std::string& weatherName) {
    const std::string biome = CleanPart(biomeName);
    const std::string weather = CleanPart(weatherName);
    if (biome.empty() && weather.empty()) return "the market";
    if (weather.empty()) return "in the " + biome;
    if (biome.empty()) return "in the market, " + weather;
    return "in the " + biome + ", " + weather;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(TraderHere, TimeText) {
    EXPECT_EQ(TraderHere_TimeText(25.0, 100.0), "day 1, morning");
    EXPECT_EQ(TraderHere_TimeText(60.0, 100.0), "day 1, afternoon");
    EXPECT_EQ(TraderHere_TimeText(150.0, 100.0), "day 2, noon");
    EXPECT_EQ(TraderHere_TimeText(0.0, 100.0), "day 1, night");
    EXPECT_EQ(TraderHere_TimeText(25.0, 0.0), "day 1");
    EXPECT_EQ(TraderHere_TimeText(25.0, std::nan("")), "day 1");
    EXPECT_EQ(TraderHere_TimeText(25.0, std::numeric_limits<double>::infinity()), "day 1");
    EXPECT_EQ(TraderHere_TimeText(25.0, -100.0), "day 1");
    EXPECT_EQ(TraderHere_TimeText(-25.0, 100.0), "day 1");
    EXPECT_EQ(TraderHere_TimeText(1e19, 1.0), "day 1");
    EXPECT_EQ(TraderHere_TimeText(1e10, 1e-310), "day 1");
}

TEST(TraderHere, PlaceText) {
    EXPECT_EQ(TraderHere_PlaceText("", ""), "the market");
    EXPECT_EQ(TraderHere_PlaceText("Birch grove", ""), "in the birch grove");
    EXPECT_EQ(TraderHere_PlaceText("Birch grove", "Rain"), "in the birch grove, rain");
    EXPECT_EQ(TraderHere_PlaceText("", "Rain"), "in the market, rain");
    EXPECT_EQ(TraderHere_PlaceText("a\n\xc2\xab\xc2\xbb b", ""), "in the a b");
    for (const char* b : {"\xc2\x01\xab", "\xc2\x7f\xab", "\xc2\xc2\xab\xab"}) {
        const std::string out = TraderHere_PlaceText(b, "");
        EXPECT_EQ(out.find("\xc2\xab"), std::string::npos);
        EXPECT_EQ(out.find("\xc2\xbb"), std::string::npos);
    }
    EXPECT_EQ(TraderHere_PlaceText(std::string(100, 'a'), ""), "in the " + std::string(40, 'a'));
    const std::string e = std::string(30, 'a') + "\xc3\xa9\xc3\xa9\xc3\xa9\xc3\xa9\xc3\xa9"; // 40 bytes
    EXPECT_EQ(TraderHere_PlaceText(e, ""), "in the " + e);
    // The cut at 40 lands on the continuation byte 0xA9; backing up to the lead 0xC3 at 39 keeps
    // valid UTF-8 with no trailing lone 0xC3.
    const std::string f = std::string(39, 'a') + "\xc3\xa9\xc3\xa9"; // 43 bytes
    EXPECT_EQ(TraderHere_PlaceText(f, ""), "in the " + std::string(39, 'a'));
}
#endif // RAYLIBGAME_UNIT_TESTS
