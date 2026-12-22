#include "structsite.h"

#include <algorithm>
#include <fstream>
#include <sstream>
#include "raymath.h"

std::map<std::string, float> Site_ParseRoofClear(const std::string& text) {
    std::map<std::string, float> table;
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream fields(line);
        std::string roof;
        float metres = 0.0f;
        if (fields >> roof >> metres && roof[0] != '#') table[roof] = std::max(0.0f, metres);
    }
    return table;
}

float Site_ClearAbove(SiteMode mode, const std::string& roof, float styleClear) {
    if (mode != SiteMode::Surface) return 0.0f;
    if (styleClear >= 0.0f) return styleClear;
    static const std::map<std::string, float> table = [] {
        std::ifstream f("resources/data/roof_clear.txt");
        std::stringstream text;
        text << f.rdbuf();
        return Site_ParseRoofClear(text.str());
    }();
    const auto it = table.find(roof);
    return it == table.end() ? 0.0f : it->second;
}

bool Site_RoofExtent(const std::vector<Part>& parts, const std::vector<SpRole>& roles, SiteRoof& out) {
    if (roles.size() != parts.size()) return false;
    SiteRoof r{ { 1 << 30, 1 << 30, 1 << 30 }, { -(1 << 30), -(1 << 30), -(1 << 30) } };
    bool roofed = false;
    std::vector<std::pair<Int3, CellShape>> fp;
    for (size_t i = 0; i < parts.size(); ++i) {
        Plot::Footprint(parts[i], fp);
        for (const auto& c : fp) {
            r.lo.x = std::min(r.lo.x, c.first.x); r.hi.x = std::max(r.hi.x, c.first.x);
            r.lo.z = std::min(r.lo.z, c.first.z); r.hi.z = std::max(r.hi.z, c.first.z);
            if (roles[i] != SpRole::Roof) continue;
            r.lo.y = std::min(r.lo.y, c.first.y); r.hi.y = std::max(r.hi.y, c.first.y);
            roofed = true;
        }
    }
    if (roofed) out = r;
    return roofed;
}

bool Site_ClearAboveEdit(const Plot& plot, const SiteRoof& roof, float height, TerrainEdit& out, float margin) {
    if (height <= 0.0f) return false;
    const Vector3 lo = { roof.lo.x * kCellSize - margin, roof.lo.y * kCellSize, roof.lo.z * kCellSize - margin };
    const Vector3 hi = { (roof.hi.x + 1) * kCellSize + margin, (roof.hi.y + 1) * kCellSize + height, (roof.hi.z + 1) * kCellSize + margin };
    out = TerrainEdit{};
    out.carve = true; out.box = true;
    out.center = plot.toBody(Vector3Scale(Vector3Add(lo, hi), 0.5f));
    out.half = Vector3Scale(Vector3Subtract(hi, lo), 0.5f);
    out.ax = plot.east; out.ay = plot.up; out.az = plot.north;
    out.radius = Vector3Length(out.half);
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <cmath>
#include <gtest/gtest.h>

namespace {
// Body point inside an oriented box edit.
bool InBox(const TerrainEdit& e, Vector3 p) {
    const Vector3 d = Vector3Subtract(p, e.center);
    return fabsf(Vector3DotProduct(d, e.ax)) <= e.half.x + 1e-3f && fabsf(Vector3DotProduct(d, e.ay)) <= e.half.y + 1e-3f
        && fabsf(Vector3DotProduct(d, e.az)) <= e.half.z + 1e-3f;
}
void TiltedPlot(Plot& plot) { // up is body x: the box must follow the plot's axes, not the body's
    plot.origin = { 100.0, 20.0, -5.0 };
    plot.east = { 0, 0, 1 }; plot.up = { 1, 0, 0 }; plot.north = { 0, 1, 0 };
}
} // namespace

TEST(StructSite, RoofTable) {
    const auto t = Site_ParseRoofClear("# gable 9\ngable 4.5\n\nnone 0\nbad\nneg -2\n");
    ASSERT_EQ(t.size(), 3u);
    EXPECT_FLOAT_EQ(t.at("gable"), 4.5f);
    EXPECT_FLOAT_EQ(t.at("neg"), 0.0f);
    EXPECT_GT(Site_ClearAbove(SiteMode::Surface, "gable", -1.0f), 0.0f);
    EXPECT_EQ(Site_ClearAbove(SiteMode::Surface, "none", -1.0f), 0.0f);
    EXPECT_EQ(Site_ClearAbove(SiteMode::Surface, "no_such_roof", -1.0f), 0.0f);
    EXPECT_EQ(Site_ClearAbove(SiteMode::Surface, "gable", 0.0f), 0.0f); // a style turns it off
    EXPECT_FLOAT_EQ(Site_ClearAbove(SiteMode::Surface, "none", 3.0f), 3.0f);
}

TEST(StructSite, OnlySurfaceClears) {
    for (SiteMode m : { SiteMode::Embedded, SiteMode::Hanging, SiteMode::CaveWall, SiteMode::Underground }) {
        EXPECT_EQ(Site_ClearAbove(m, "gable", -1.0f), 0.0f);
        EXPECT_EQ(Site_ClearAbove(m, "gable", 8.0f), 0.0f);
    }
}

TEST(StructSite, EveryStyleRoofIsListed) {
    for (const char* culture : { "medieval", "colony", "native", "steampunk" }) {
        const BuildingStyle* st = StructStyle_Get(culture);
        ASSERT_TRUE(st != nullptr) << culture;
        for (const auto& roof : st->roofs)
            if (roof.first != "none") { EXPECT_GT(Site_ClearAbove(SiteMode::Surface, roof.first, -1.0f), 0.0f) << roof.first; }
    }
}

TEST(StructSite, RoofExtent) {
    std::vector<Part> parts = { Part{ PartType::Cube, Int3{ 0, 0, 0 }, 0, 0 }, Part{ PartType::Cube, Int3{ 5, 3, 2 }, 0, 0 },
                                Part{ PartType::Cube, Int3{ 1, 5, 1 }, 0, 0 } };
    std::vector<SpRole> roles = { SpRole::Wall, SpRole::Roof, SpRole::Roof };
    SiteRoof r{};
    ASSERT_TRUE(Site_RoofExtent(parts, roles, r));
    EXPECT_TRUE((r.lo == Int3{ 0, 3, 0 }));
    EXPECT_TRUE((r.hi == Int3{ 5, 5, 2 }));
    roles = { SpRole::Wall, SpRole::Wall, SpRole::Wall };
    EXPECT_FALSE(Site_RoofExtent(parts, roles, r));
    roles.pop_back();
    EXPECT_FALSE(Site_RoofExtent(parts, roles, r));
}

TEST(StructSite, ClearAboveEdit) {
    Plot plot;
    TiltedPlot(plot);
    const SiteRoof roof{ { 2, 6, 4 }, { 9, 8, 7 } }; // x 1..5 m, roof y 3..4.5 m, z 2..4 m
    TerrainEdit e{};
    EXPECT_FALSE(Site_ClearAboveEdit(plot, roof, 0.0f, e));
    ASSERT_TRUE(Site_ClearAboveEdit(plot, roof, 6.0f, e));
    EXPECT_TRUE(e.carve && e.box && !e.softOnly && !e.fill); // rock goes too: the #3980 outcrop
    EXPECT_TRUE(InBox(e, plot.toBody({ 3.0f, 10.4f, 3.0f })));  // 6 m over the ridge
    EXPECT_TRUE(InBox(e, plot.toBody({ 0.1f, 3.1f, 4.9f })));   // the margin, at the eaves
    EXPECT_FALSE(InBox(e, plot.toBody({ 3.0f, 10.6f, 3.0f }))); // above the clear height
    EXPECT_FALSE(InBox(e, plot.toBody({ 3.0f, 2.9f, 3.0f })));  // under the eaves
    EXPECT_FALSE(InBox(e, plot.toBody({ -0.1f, 5.0f, 3.0f }))); // past the margin
    EXPECT_NEAR(e.radius, Vector3Length(e.half), 1e-4f);
}

TEST(StructSite, BuiltRoofsAreCovered) {
    int built = 0;
    for (const char* kind : { "cottage", "hall", "hab", "depot", "temple", "workshop" }) {
        const StructKind* k = StructKind_Get(kind);
        ASSERT_TRUE(k != nullptr) << kind;
        for (const std::string& culture : k->cultures) {
            SiteBrief brief;
            brief.building = kind; brief.culture = culture; brief.size = "tiny"; brief.storeys = k->storeysMin;
            SpBuilt out;
            std::vector<SpIssue> issues;
            SiteRoof roof{};
            if (!StructPlan_BuildV2(brief, 3u, out, issues) || !Site_RoofExtent(out.parts, out.roles, roof)) continue;
            ++built;
            Plot plot;
            TiltedPlot(plot);
            TerrainEdit e{};
            ASSERT_TRUE(Site_ClearAboveEdit(plot, roof, 6.0f, e));
            std::vector<std::pair<Int3, CellShape>> fp;
            for (size_t i = 0; i < out.parts.size(); ++i) {
                if (out.roles[i] != SpRole::Roof) continue;
                Plot::Footprint(out.parts[i], fp);
                for (const auto& c : fp)
                    ASSERT_TRUE(InBox(e, plot.toBody({ (c.first.x + 0.5f) * kCellSize, (c.first.y + 1) * kCellSize + 5.9f, (c.first.z + 0.5f) * kCellSize })))
                        << kind << " " << culture;
            }
        }
    }
    EXPECT_GT(built, 0);
}
#endif
