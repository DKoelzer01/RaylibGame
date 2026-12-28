// (#2516, board 14080) The 10 m pass of the terrain stack (src/engine/stack/fine_erosion.h, work()) on the graphics card: what
// its shaders share. The SAME WHOLE NUMBERS as the CPU, with cornerPass 1: every division is one of whole numbers, or a guess
// in floats put right by its whole-number remainder. "By node": the n nodes of all units, unit after unit; else by place in the
// window. Run by src/engine/stack/fine_gpu.cpp, which has the same numbers for the buffers.
#extension GL_ARB_gpu_shader_int64 : require
layout(local_size_x = 128) in;
layout(location = 0) uniform int step;
layout(location = 1) uniform uint level;
layout(std430, binding = 0) readonly buffer Settings { uint n, units, window; int W, steps, cut, corner, bend, span, ease, tall; } P;
#define READ(slot, type, name) layout(std430, binding = slot) readonly buffer B##slot { type name[]; }
#define BOTH(slot, type, name) layout(std430, binding = slot) buffer B##slot { type name[]; }
struct Level { uint x, y, z, count, base; };          // x, y, z: the groups of its dispatch
struct Flow { uint areaLo, areaHi, givers, way; }; // way: see the route. One record a node, not a buffer each: a level's nodes lie all over the window, so every read is one from afar
struct Cut { int z, lo, was, pull1, pull2; uint way; int none1, none2; }; // the same for the cut
struct Unit { uint sumLo, sumHi, gaveLo, gaveHi; int64_t start, before, weight, back; };
const int DX[8] = int[8](1, -1, 0, 0, 1, -1, 1, -1), DY[8] = int[8](0, 0, 1, -1, 1, 1, -1, -1);
int nb(int k) { return DY[k] * P.W + DX[k]; }
