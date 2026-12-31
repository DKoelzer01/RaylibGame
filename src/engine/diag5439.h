// (#5439 diag only, throwaway) First-frame timing for the 13-plot first layout.
// Armed by tests/scenarios/diag_5439_firstframe.cpp right after placement returns, so the
// timed frame is the main-loop iteration in which placement happened (Scenario_Frame runs
// before the step loop). Brackets in main.cpp are side by side, never nested; Sync's inner
// brackets in factory.cpp are nested inside the Sync bracket. Nothing here is pushed.
#pragma once
#include <chrono>
#include <cstdio>
#include <vector>

namespace Diag5439 {
inline bool armed = false;   // placement done, waiting for a frame with >= 1 sim step
inline bool active = false;  // inside the timed frame
inline bool done = false;    // table printed at EndDrawing
inline bool inSync = false;  // main thread is inside Factory::Sync

inline std::chrono::steady_clock::time_point frameStart, stepStart, mark;
inline int stepsInFrame = 0;
inline double weatherMs = 0, syncMs = 0, factoryRestMs = 0, fluidsMs = 0, restStepMs = 0, drawMs = 0;
inline std::vector<double> syncPerStep;
// Sync inner parts (accumulated over the timed frame's Sync calls).
inline double syncLayoutMs = 0, syncBodyOtherMs = 0, syncTailMs = 0;

inline double msSince(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

inline void Arm() { armed = true; active = false; done = false; syncPerStep.clear(); }

// Called at the top of every sim step. First step after arming starts the timed frame.
inline void StepBegin(int simSteps) {
    if (!armed || done) return;
    if (!active) { active = true; frameStart = std::chrono::steady_clock::now(); stepsInFrame = simSteps; weatherMs = syncMs = factoryRestMs = fluidsMs = restStepMs = drawMs = 0; syncLayoutMs = syncBodyOtherMs = syncTailMs = 0; }
    stepStart = std::chrono::steady_clock::now();
}
inline void WeatherBegin() { if (active) mark = std::chrono::steady_clock::now(); }
inline void WeatherEnd() { if (active) { weatherMs += msSince(mark); restStepMs += msSince(stepStart) - 0; } }
// restStepMs accounting: WeatherEnd adds the pre-weather segment via StepBegin segment below.
inline void SyncBegin() { if (active) { mark = std::chrono::steady_clock::now(); inSync = true; } }
inline void SyncEnd() { if (active) { inSync = false; const double m = msSince(mark); syncMs += m; syncPerStep.push_back(m); mark = std::chrono::steady_clock::now(); } }
inline void FactoryRestEnd() { if (active) { factoryRestMs += msSince(mark); mark = std::chrono::steady_clock::now(); } }
inline void FluidsBegin() { if (active) { restStepMs += msSince(mark); mark = std::chrono::steady_clock::now(); } }
inline void FluidsEnd() { if (active) { fluidsMs += msSince(mark); mark = std::chrono::steady_clock::now(); } }
inline void StepEnd() { if (active) restStepMs += msSince(mark); }
inline void DrawBegin() { if (active) mark = std::chrono::steady_clock::now(); }
inline void DrawEnd() {
    if (!active) return;
    drawMs = msSince(mark);
    const double frame = msSince(frameStart);
    const double stepSum = weatherMs + syncMs + factoryRestMs + fluidsMs + restStepMs;
    printf("diag5439: frame %.2f ms (steps %d): weather %.2f, Sync %.2f, factory-rest %.2f, fluids %.2f, rest-of-step %.2f, draw %.2f, rest %.2f\n",
           frame, stepsInFrame, weatherMs, syncMs, factoryRestMs, fluidsMs, restStepMs, drawMs, frame - stepSum - drawMs);
    printf("diag5439: Sync per step:");
    for (double v : syncPerStep) printf(" %.2f", v);
    printf("\n");
    printf("diag5439: Sync inner: layout/scan %.2f, body-other %.2f, tail %.2f, sum %.2f (Sync %.2f)\n",
           syncLayoutMs, syncBodyOtherMs, syncTailMs, syncLayoutMs + syncBodyOtherMs + syncTailMs, syncMs);
    active = false; armed = false; done = true;
}
} // namespace Diag5439
