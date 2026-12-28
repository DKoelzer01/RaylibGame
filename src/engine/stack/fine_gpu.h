#ifndef STACK_FINE_GPU_H
#define STACK_FINE_GPU_H

// (#2516, board 14080) TRIAL, off by default: the steps of the 10 m pass (fine_erosion.h) on the graphics card.
// RAYLIBGAME_STACK_GPU=<km>,<world km>,<seed>,<CPU threads>,<step to look at, -1: none>,<timed runs> with --test-terrain-gpu.
// Runs fine10 on the CPU, then its steps on the card (the flood's levels come from the CPU run), then the rest on the CPU,
// and compares every whole number. Returns 0 where all are the same.
int StackFineGpuTrial(const char* what);

#endif // STACK_FINE_GPU_H
