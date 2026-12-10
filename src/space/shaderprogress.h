#pragma once
// (#2240) "Compiling shaders" in a bottom corner while the compute shaders compile in the background (Compute_Prewarm,
// shaderasync.h): a cold driver cache takes many seconds, and the game looked frozen meanwhile (#2238). On the menus, the
// loading screens and in game; it fades out once every compile is done. Nothing shows when none were started (the binary
// cache had them all, or the driver has no parallel compile).

struct ShaderProgressView {
    bool visible = false;
    int done = 0, total = 0;
    float alpha = 0.0f;       // 1 while compiling and briefly after, then down to 0
};

// The state the fade needs (when the last compile finished). update() is the bar's logic, apart from drawing.
struct ShaderProgress {
    double doneAt = -1.0;
    ShaderProgressView update(int total, int pending, double now);
};
constexpr double kShaderProgressHold = 1.2;  // seconds "Shaders ready" stays at full strength
constexpr double kShaderProgressFade = 0.8;  // seconds it then takes to fade out

void ShaderProgress_Draw();               // the game's bar, from Compute_PrewarmStarted / Compute_PrewarmPending
ShaderProgressView ShaderProgress_Last(); // what the last ShaderProgress_Draw showed (tests)
float ShaderProgress_PeakAlpha();         // the strongest it has been drawn this run (tests: it did show)
