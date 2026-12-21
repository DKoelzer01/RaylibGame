#pragma once
// (#3696) Per-frame server-side budget for spell voxel edits (performance only): edits within the frame budget
// apply at once, the rest queue FIFO and Drain applies them in order on later frames. Main thread only.
#include "voxel.h" // TerrainEdit
#include <cstddef>
#include <cstdint>
namespace SpellEditBudget {
constexpr int kMaxEditsPerFrame = 32; // GUESS, edits per frame; ~960/s at 30 fps
using ApplyFn = void (*)(uint64_t bodyNetId, const TerrainEdit& e);
void SetApply(ApplyFn fn); // Drain's apply function; nullptr: Drain drops the queue
ApplyFn GetApply();
void BeginFrame(); // reset the per-frame counter; once per frame
bool Allow(); // true if this edit may apply now (counts against the budget); false when over
void Defer(uint64_t bodyNetId, const TerrainEdit& e); // queue an edit (FIFO); only after Allow() is false
size_t Queued();
void Drain(); // apply queued edits in order while Allow() is true; the rest stay queued, in order
void Clear(); // drop the queue and reset the counter (world unload, tests)
}
