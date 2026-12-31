// (#5439 diag only, throwaway) First-frame timing for the 13-plot first layout, budgeted run.
// Armed by tests/scenarios/diag_5439_firstframe.cpp right after placement returns. With the
// 12 ms mesh budget on, frames are recorded until no plot has a dirty key left. Brackets in
// main.cpp are side by side, never nested; Sync's inner brackets in factory.cpp are nested
// inside the Sync bracket. Nothing here is pushed.
#pragma once
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <x86intrin.h>

namespace Diag5439 {
inline const bool kFine = getenv("RAYLIBGAME_DIAG_6693_FINE") != nullptr; // (#6693) per-call rdtsc timers in buildSection
inline const bool kDiff = getenv("RAYLIBGAME_DIAG_6693_DIFF") != nullptr; // (#6693) triangle diff per section (spoils timings)
// (#6693) buildSection buckets
enum { bSetup, bCellSky, bRays, bAo, bSunShut, bVertex, bFaces, bSort, bUpload, bTeardown, bN };
inline const char* kBucket[bN] = { "setup(free old,sky cache)", "cell sky", "sky rays", "corner AO", "sun-shut march", "vertex light lookup/avg", "faces clip/cull/emit", "glass sort/copy", "fill mesh buffers", "teardown(free temporaries)" };
inline bool armed = false;   // placement done, recording frames
inline bool active = false;  // inside a recorded frame (from first sim step to EndDrawing)
inline bool done = false;    // summary printed, all dirty keys clear
inline bool inSync = false;  // main thread is inside Factory::Sync
inline int frameLimit = -1;  // (#5439 realistic) record exactly this many frames, then print; -1 = until dirty keys clear
inline const char* runLabel = "";
inline double longestBuildSectionMs = 0; // meshDirty, only while armed

struct Frame {
    int steps = 0;
    double frame = 0, weather = 0, sync = 0, factoryRest = 0, fluids = 0, restStep = 0, draw = 0, rest = 0;
    double farUpdate = 0, plotDraw = 0;
    double meshCollect = 0, meshBuild = 0, meshErase = 0, meshTotal = 0; // meshDirty split
    double drawHead = 0, drawChildren = 0, drawFarSphere = 0, drawSetup = 0, drawFarTiles = 0, drawTerrain = 0; // rest of Planetoid::draw
    double drawScene = 0, drawPost = 0; // (#6693) world.drawScene vs everything after it to EndDrawing
    double sceneShadow = 0; // (#6693) shadow cascades inside drawScene
    double sceneObjects = 0; // (#6693) mid+near object draw loops inside drawScene
    double sceneFoliage = 0; // (#6693) drawFoliage loop inside drawScene
    double sceneTail = 0; // (#6693) drawScene after foliage to the water mark
    double sceneWater = 0; // (#6693) drawTransparent loop inside the water pass
    double bsSky = 0, bsLoop = 0, bsSplit = 0, bsUpload = 0, bsOther = 0; // (#6693) buildSection phases
    long bsSections = 0, bsCells = 0, bsTris = 0, bsProbes = 0, bsHits = 0; // (#6693) buildSection counts
    std::vector<double> syncPerStep;
    std::vector<std::pair<const char*, double>> laps; // (#6693) CPU time between GPU/CPU marks across the whole draw
    double grApply = 0, grBase = 0, grPublish = 0, grSet = 0, grRemesh = 0; long grPlots = 0, grDelta = 0, grBases = 0;
    double bs[bN] = {};
    std::vector<std::string> secs;
};
inline std::vector<Frame> frames;
inline Frame cur;
inline std::chrono::steady_clock::time_point frameStart, stepStart, mark, farMark, partsMark, sceneMark, sceneMark2;
// Sync inner parts (accumulated over the whole run).
inline double syncLayoutMs = 0, syncBodyOtherMs = 0, syncTailMs = 0;

inline double msSince(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

inline void Arm() { frameLimit = -1; runLabel = ""; armed = true; active = false; done = false; frames.clear(); syncLayoutMs = syncBodyOtherMs = syncTailMs = 0; longestBuildSectionMs = 0; }
inline void ArmFrames(int n, const char* label) { frameLimit = n; runLabel = label ? label : ""; armed = true; active = false; done = false; frames.clear(); syncLayoutMs = syncBodyOtherMs = syncTailMs = 0; longestBuildSectionMs = 0; }

// Called at the top of every sim step. A frame with >= 1 step starts a record.
inline void StepBegin(int simSteps) {
    if (!armed || done) return;
    if (!active) { active = true; cur = Frame{}; cur.steps = simSteps; frameStart = std::chrono::steady_clock::now(); }
    stepStart = std::chrono::steady_clock::now();
}
inline void WeatherBegin() { if (active) { cur.restStep += msSince(stepStart); mark = std::chrono::steady_clock::now(); } }
inline void WeatherEnd() { if (active) cur.weather += msSince(mark); }
inline void SyncBegin() { if (active) { mark = std::chrono::steady_clock::now(); inSync = true; } }
inline void SyncEnd() { if (active) { inSync = false; const double m = msSince(mark); cur.sync += m; cur.syncPerStep.push_back(m); mark = std::chrono::steady_clock::now(); } }
inline void FactoryRestEnd() { if (active) { cur.factoryRest += msSince(mark); mark = std::chrono::steady_clock::now(); } }
inline void FluidsBegin() { if (active) { cur.restStep += msSince(mark); mark = std::chrono::steady_clock::now(); } }
inline void FluidsEnd() { if (active) { cur.fluids += msSince(mark); mark = std::chrono::steady_clock::now(); } }
inline void StepEnd() { if (active) cur.restStep += msSince(mark); }
inline void FarBegin() { if (active) farMark = std::chrono::steady_clock::now(); }
inline void FarEnd() { if (active) cur.farUpdate += msSince(farMark); }
inline void PlotDrawBegin() { if (active) partsMark = std::chrono::steady_clock::now(); }
inline void PlotDrawEnd() { if (active) cur.plotDraw += msSince(partsMark); }
// meshDirty split (plots.cpp): collect+sort, buildSection summed, erase.
inline void MeshBegin() { if (active) farMark = std::chrono::steady_clock::now(); } // no reset: meshDirty runs twice a frame, parts accumulate
inline void MeshCollectEnd() { if (active) { cur.meshCollect += msSince(farMark); farMark = std::chrono::steady_clock::now(); } }
inline void MeshBuildAdd(double ms) { if (active) cur.meshBuild += ms; }
inline void MeshEraseBegin() { if (active) farMark = std::chrono::steady_clock::now(); }
inline void MeshEnd() { if (active) { cur.meshErase += msSince(farMark); cur.meshTotal = cur.meshCollect + cur.meshBuild + cur.meshErase; } }
// Rest of Planetoid::draw (world.cpp), each bracket its own segment.
inline void DrawHeadEnd() { if (active) cur.drawHead += msSince(farMark); }
inline void DrawChildrenBegin() { if (active) farMark = std::chrono::steady_clock::now(); }
inline void DrawChildrenEnd() { if (active) cur.drawChildren += msSince(farMark); }
inline void DrawFarSphereBegin() { if (active) farMark = std::chrono::steady_clock::now(); }
inline void DrawFarSphereEnd() { if (active) cur.drawFarSphere += msSince(farMark); }
inline void DrawSetupBegin() { if (active) farMark = std::chrono::steady_clock::now(); }
inline void DrawSetupEnd() { if (active) cur.drawSetup += msSince(farMark); }
inline void DrawFarTilesBegin() { if (active) farMark = std::chrono::steady_clock::now(); }
inline void DrawFarTilesEnd() { if (active) cur.drawFarTiles += msSince(farMark); }
inline void DrawTerrainBegin() { if (active) farMark = std::chrono::steady_clock::now(); }
inline void DrawTerrainEnd() { if (active) cur.drawTerrain += msSince(farMark); }
inline void PrintSummary(); // defined below
inline void SceneShadowBegin() { if (active) sceneMark2 = std::chrono::steady_clock::now(); }
inline void SceneShadowEnd() { if (active) cur.sceneShadow += msSince(sceneMark2); }
inline void SceneObjectsBegin() { if (active) sceneMark2 = std::chrono::steady_clock::now(); }
inline void SceneObjectsEnd() { if (active) cur.sceneObjects += msSince(sceneMark2); }
inline void SceneFoliageBegin() { if (active) sceneMark2 = std::chrono::steady_clock::now(); }
inline void SceneFoliageEnd() { if (active) cur.sceneFoliage += msSince(sceneMark2); }
inline void SceneTailBegin() { if (active) sceneMark2 = std::chrono::steady_clock::now(); }
inline void SceneTailEnd() { if (active) cur.sceneTail += msSince(sceneMark2); }
inline void SceneWaterBegin() { if (active) sceneMark2 = std::chrono::steady_clock::now(); }
inline void SceneWaterEnd() { if (active) cur.sceneWater += msSince(sceneMark2); }
inline void DrawSceneBegin() { if (active) sceneMark = std::chrono::steady_clock::now(); }
inline std::chrono::steady_clock::time_point lapMark;
inline void Lap(const char* name) {
    if (!active) return;
    const auto now = std::chrono::steady_clock::now();
    const double ms = std::chrono::duration<double, std::milli>(now - lapMark).count();
    lapMark = now;
    for (auto& l : cur.laps) if (std::strcmp(l.first, name) == 0) { l.second += ms; return; }
    cur.laps.push_back({ name, ms });
}
inline void DrawSceneEnd() { if (active) { Lap("(end of drawScene)"); cur.drawScene += msSince(sceneMark); sceneMark = std::chrono::steady_clock::now(); } }
inline void DrawPostEnd() { if (active) { Lap("(post drawScene)"); cur.drawPost += msSince(sceneMark); } }
inline void BsAdd(double sky, double loop, double split, double upload, double other, long sections, long cells, long tris, long probes, long hits) {
    if (!active) return;
    cur.bsSky += sky; cur.bsLoop += loop; cur.bsSplit += split; cur.bsUpload += upload; cur.bsOther += other;
    cur.bsSections += sections; cur.bsCells += cells; cur.bsTris += tris; cur.bsProbes += probes; cur.bsHits += hits;
}
inline void DrawBegin() { if (active) lapMark = mark = std::chrono::steady_clock::now(); }
inline void DrawEnd() {
    if (!active) return;
    Lap("(EndDrawing)");
    cur.draw = msSince(mark);
    cur.frame = msSince(frameStart);
    cur.rest = cur.frame - (cur.weather + cur.sync + cur.factoryRest + cur.fluids + cur.restStep) - cur.draw;
    frames.push_back(cur);
    active = false;
    if (frameLimit > 0 && (int)frames.size() >= frameLimit) PrintSummary();
}
inline void PrintSummary() {
    if (done || frames.empty()) return;
    const Frame& first = frames.front();
    const Frame* worst = &first;
    for (const Frame& f : frames) if (f.frame > worst->frame) worst = &f;
    double total = 0, w = 0, s = 0, fr = 0, fl = 0, rs = 0, d = 0, fu = 0, pd = 0;
    for (const Frame& f : frames) { total += f.frame; w += f.weather; s += f.sync; fr += f.factoryRest; fl += f.fluids; rs += f.restStep; d += f.draw; fu += f.farUpdate; pd += f.plotDraw; }
    printf("diag5439: frames %zu, total %.2f ms; first frame %.2f ms (steps %d): weather %.2f, Sync %.2f, factory-rest %.2f, fluids %.2f, rest-of-step %.2f, draw %.2f (farUpdate %.2f, Plot::draw %.2f), rest %.2f\n",
           frames.size(), total, first.frame, first.steps, first.weather, first.sync, first.factoryRest, first.fluids, first.restStep, first.draw, first.farUpdate, first.plotDraw, first.rest);
    printf("diag5439 [%s]: worst frame #%zu %.2f ms (steps %d): weather %.2f, Sync %.2f, factory-rest %.2f, fluids %.2f, rest-of-step %.2f, draw %.2f (farUpdate %.2f, Plot::draw %.2f), rest %.2f\n",
           runLabel, &*worst - &frames[0] + 1, worst->frame, worst->steps, worst->weather, worst->sync, worst->factoryRest, worst->fluids, worst->restStep, worst->draw, worst->farUpdate, worst->plotDraw, worst->rest);
    printf("diag5439 [%s]: worst frame draw split: head(SyncGrassBlockers) %.2f, children %.2f, farSphere %.2f, setup %.2f, farUpdate %.2f, meshDirty %.2f (collect %.2f, buildSection %.2f, erase %.2f), Plot::draw %.2f, farTiles %.2f, terrain %.2f, unaccounted %.2f\n",
           runLabel, worst->drawHead, worst->drawChildren, worst->drawFarSphere, worst->drawSetup, worst->farUpdate, worst->meshTotal, worst->meshCollect, worst->meshBuild, worst->meshErase, worst->plotDraw, worst->drawFarTiles, worst->drawTerrain,
           worst->draw - (worst->drawHead + worst->drawChildren + worst->drawFarSphere + worst->drawSetup + worst->farUpdate + worst->meshTotal + worst->plotDraw + worst->drawFarTiles + worst->drawTerrain));
    if (frameLimit > 0) {
        for (size_t i = 0; i < frames.size(); ++i) {
            const Frame& f = frames[i];
            printf("diag5439 [%s] frame #%zu: %.2f ms, Sync %.2f, factory-rest %.2f, draw %.2f (head %.2f, farUpdate %.2f, meshDirty %.2f [collect %.2f, build %.2f, erase %.2f], Plot::draw %.2f, unaccounted %.2f)\n",
                   runLabel, i + 1, f.frame, f.sync, f.factoryRest, f.draw, f.drawHead, f.farUpdate, f.meshTotal, f.meshCollect, f.meshBuild, f.meshErase, f.plotDraw,
                   f.draw - (f.drawHead + f.drawChildren + f.drawFarSphere + f.drawSetup + f.farUpdate + f.meshTotal + f.plotDraw + f.drawFarTiles + f.drawTerrain));
        }
    }
    printf("diag5439: first frame draw split: head %.2f, children %.2f, farSphere %.2f, setup %.2f, farUpdate %.2f, meshDirty %.2f (collect %.2f, buildSection %.2f, erase %.2f), Plot::draw %.2f, farTiles %.2f, terrain %.2f, unaccounted %.2f\n",
           first.drawHead, first.drawChildren, first.drawFarSphere, first.drawSetup, first.farUpdate, first.meshTotal, first.meshCollect, first.meshBuild, first.meshErase, first.plotDraw, first.drawFarTiles, first.drawTerrain,
           first.draw - (first.drawHead + first.drawChildren + first.drawFarSphere + first.drawSetup + first.farUpdate + first.meshTotal + first.plotDraw + first.drawFarTiles + first.drawTerrain));
    printf("diag5439: sums over all frames: weather %.2f, Sync %.2f, factory-rest %.2f, fluids %.2f, rest-of-step %.2f, draw %.2f (farUpdate %.2f, Plot::draw %.2f)\n",
           w, s, fr, fl, rs, d, fu, pd);
    printf("diag5439: longest single buildSection %.2f ms; Sync inner sums: layout/scan %.2f, body-other %.2f, tail %.2f\n",
           longestBuildSectionMs, syncLayoutMs, syncBodyOtherMs, syncTailMs);
    printf("diag5439 [%s]: worst frame drawScene %.2f (shadow cascades %.2f, object loops %.2f, foliage %.2f, tail-to-water %.2f, water drawTransparent %.2f), post-drawScene %.2f; buildSection phases: sky probes %.2f, loop(excl. sky) %.2f, glass split %.2f, upload %.2f, other %.2f (sum %.2f vs meshBuild %.2f); sections %ld, cells %ld, triangles %ld, probes %ld (cache hits %ld)\n",
           runLabel, worst->drawScene, worst->sceneShadow, worst->sceneObjects, worst->sceneFoliage, worst->sceneTail, worst->sceneWater, worst->drawPost, worst->bsSky, worst->bsLoop, worst->bsSplit, worst->bsUpload, worst->bsOther,
           worst->bsSky + worst->bsLoop + worst->bsSplit + worst->bsUpload + worst->bsOther, worst->meshBuild,
           worst->bsSections, worst->bsCells, worst->bsTris, worst->bsProbes, worst->bsHits);
    printf("diag6693 [%s]: worst frame %.2f draw %.2f; grass: apply %.2f (of it base build %.2f, %ld plots), publish %.2f, setBlockers %.2f, requestRemesh %.2f; plots published %ld, delta entries copied %ld\n",
           runLabel, worst->frame, worst->draw, worst->grApply, worst->grBase, worst->grBases, worst->grPublish, worst->grSet, worst->grRemesh, worst->grPlots, worst->grDelta);
    double bsSum = 0; for (int i = 0; i < bN; ++i) bsSum += worst->bs[i];
    printf("diag6693 [%s]: buildSection %.2f = ", runLabel, worst->meshBuild);
    for (int i = 0; i < bN; ++i) printf("%s %.2f; ", kBucket[i], worst->bs[i]);
    printf("sum %.2f (fine=%d diff=%d)\n", bsSum, (int)kFine, (int)kDiff);
    for (const auto& l : worst->secs) printf("diag6693 [%s]: %s\n", runLabel, l.c_str());
    printf("diag6693 [%s]: draw laps (name = the mark ending the segment):", runLabel);
    for (const auto& l : worst->laps) printf(" | %s %.2f", l.first, l.second);
    printf("\n");
    armed = false; done = true;
}
} // namespace Diag5439
