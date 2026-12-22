#ifndef FLUID_TILEBUF_H
#define FLUID_TILEBUF_H

// The GL buffer behind the water surface's tiles (fluid.cpp, "The buffer"; #3450). It is here so fluid.cpp makes no GL
// calls (#4907): the sim decides what to write, this file writes it. One buffer; offsets and sizes in bytes; main thread.
namespace FluidTileBuffer {
    bool Available();                  // compute is there (false: a headless server); nothing below is called without it
    // Makes or grows the buffer to newBytes: the first keepBytes are copied, the rest is set from tail.
    void Grow(unsigned keepBytes, unsigned newBytes, const void* tail);
    void Upload(const void* data, unsigned size, unsigned offset);
    void CopyWithin(unsigned from, unsigned to, unsigned size); // on the GPU; the ranges do not overlap
    void Download(void* dest, unsigned size);                   // stalls: tests
    void Destroy();                    // no-op without a buffer
    unsigned Id();                     // the GL name (0: none)
}

#endif
