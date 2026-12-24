#include "translucent.h"

#include "rlgl.h"

#include <algorithm>
#include <cstdlib>
#include <numeric>
#include <vector>

#include "envflag.h"

namespace {
struct Item { float distanceSq; std::function<void()> draw; };
std::vector<Item> gItems;
int gLastCount = 0;
bool gFrontPass = false;
}

bool Translucent_FrontPass() { return gFrontPass; }

bool Translucent_Enabled() {
    static const bool on = [] { const char* e = getenv("RAYLIBGAME_TRANSLUCENT"); return !(e && e[0]) || EnvFlag("RAYLIBGAME_TRANSLUCENT"); }();
    return on;
}

void Translucent_Submit(float distanceSq, std::function<void()> draw) {
    gItems.push_back({ distanceSq, std::move(draw) });
}

bool Translucent_BindOnce(const std::function<void(Shader&)>& bind, Shader& sh) {
    if (!bind || gFrontPass) return false;
    bind(sh);
    return true;
}

void Translucent_SortOrder(const float* distanceSq, int n, int* order) {
    std::iota(order, order + n, 0);
    std::stable_sort(order, order + n, [&](int a, int b) { return distanceSq[a] > distanceSq[b]; });
}

void Translucent_Flush() {
    gLastCount = (int)gItems.size();
    if (gItems.empty()) return;
    std::vector<float> d(gItems.size());
    for (size_t i = 0; i < gItems.size(); ++i) d[i] = gItems[i].distanceSq;
    std::vector<int> order(gItems.size());
    Translucent_SortOrder(d.data(), (int)d.size(), order.data());
    rlDrawRenderBatchActive();
    rlDisableDepthMask();
    rlEnableColorBlend();
    rlSetBlendFactors(RL_ONE, RL_ONE_MINUS_SRC_ALPHA, RL_FUNC_ADD);
    rlSetBlendMode(RL_BLEND_CUSTOM);
    rlEnableBackfaceCulling();
    for (int i : order) {
        rlSetCullFace(RL_CULL_FACE_FRONT); // the far side first
        gFrontPass = false;
        gItems[i].draw();
        rlDrawRenderBatchActive();
        rlSetCullFace(RL_CULL_FACE_BACK);
        gFrontPass = true;
        gItems[i].draw();
        rlDrawRenderBatchActive();
    }
    gFrontPass = false;
    rlSetBlendMode(RL_BLEND_ALPHA);
    rlEnableDepthMask();
    gItems.clear();
}

int Translucent_LastCount() { return gLastCount; }
int Translucent_Pending() { return (int)gItems.size(); }

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
TEST(Translucent, FlushOrderIsFarToNearAndStableForTies) {
    const float d[5] = { 4.0f, 100.0f, 4.0f, 0.5f, 100.0f };
    int order[5];
    Translucent_SortOrder(d, 5, order);
    const int want[5] = { 1, 4, 0, 2, 3 };
    for (int i = 0; i < 5; ++i) EXPECT_EQ(order[i], want[i]) << "position " << i;
}
TEST(Translucent, LightingBindsOncePerItemNotPerPass) { // (#4865) 2 passes per item: 1 bind, was 2
    int binds = 0;
    const std::function<void(Shader&)> bind = [&](Shader&) { ++binds; };
    Shader sh{};
    for (int item = 0; item < 3; ++item) {
        gFrontPass = false; Translucent_BindOnce(bind, sh);
        gFrontPass = true;  Translucent_BindOnce(bind, sh);
    }
    gFrontPass = false;
    EXPECT_EQ(binds, 3);
    EXPECT_FALSE(Translucent_BindOnce(nullptr, sh));
}
#endif
