#pragma once
#include <cstdint>

// (#5302) Which parts of one body's LOD selection (UpdateLod) run this frame. Not slicing: all of them, the frame a
// selection is needed. Slicing: one a frame, over kParts frames (frames, not time: what a frame does doesn't depend on
// its length). The caller carries node keys between the parts, never node pointers.
struct LodSlice {
    enum : unsigned { kCollect = 1, kDraw = 2, kSweep = 4, kAll = 7 };
    static constexpr int kParts = 3;
    int next = 0; // the part due next; above 0 a selection is under way

    // needed: a new selection is wanted (dirty or the camera moved). One under way is finished first; with slicing
    // switched off under way, a whole selection runs instead (the camera may have stopped, so `needed` can be false,
    // and what was collected would never be drawn).
    unsigned Step(bool needed, bool slicing) {
        if (next == 0 && !needed) return 0;
        if (!slicing) { next = 0; return kAll; }
        const unsigned part = 1u << next;
        next = (next + 1) % kParts;
        return part;
    }
};
