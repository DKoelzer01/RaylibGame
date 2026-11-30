#ifndef TRANSLUCENT_H
#define TRANSLUCENT_H

#include <functional>

// (#2581) The translucent queue: glass parts now; translucent terrain, Blend art models and ghosts later
// (plan: https://claude.ai/artifact/DPtC2GnBuFZCo9GmJiNKwY). Producers submit one item per section, chunk or instance
// during the opaque pass; the scene flushes the queue once, far to near, after the water and the art models.
// Flush state: depth test on, depth write off (SSAO, contact shadows and the Hi-Z cull read opaque depth only),
// premultiplied blending (ONE, ONE_MINUS_SRC_ALPHA), and each item drawn twice: back faces, then front faces, which
// orders a convex pane, block or shell correctly. The draw binds its own shader and lighting (the flush runs after
// other passes changed the GL state).
// RAYLIBGAME_TRANSLUCENT=0: producers draw these materials opaque as before (A/B).
bool Translucent_Enabled();
void Translucent_Submit(float distanceSq, std::function<void()> draw);
// Inside a draw callback: true in its second (front-face) call. Lines and other unculled geometry draw only then, or
// they would blend twice.
bool Translucent_FrontPass();
int Translucent_Pending();  // items waiting for the next flush
void Translucent_Flush();   // draws and empties the queue
int Translucent_LastCount(); // items drawn by the last flush (tests, the profiler)

// The order the flush draws items in (far to near; equal distances keep their submit order). Exposed for the unit test.
void Translucent_SortOrder(const float* distanceSq, int n, int* order);

#endif
