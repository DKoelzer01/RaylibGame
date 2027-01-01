#version 430

// Gaussian splat prototype (#3834 step 2, Splat in src/engine/splat.h): one instanced quad per splat.
// The C++ side uploads the Splat vector verbatim: 32 bytes = 8 uints per splat. Words 0-5 are the position and scale
// floats, word 6 is the rotation quaternion (int8 w,x,y,z scaled by 127, w in the low byte), word 7 is r,g,b,opacity
// (uint8, r in the low byte). GL 4.3 has no 8-bit storage types, so the bytes are unpacked by hand.
// Binding 21 is free: 0-15 are the compute passes' buffers, 20 is art.vs's Joints.
layout(std430, binding = 21) readonly buffer Splats { uint words[]; };
layout(std430, binding = 23) readonly buffer Sorted { uint idx[]; }; // (#3834 step 3) draw order: splat_sort.comp's output, identity when compute is off or RAYLIBGAME_SPLAT_SORT=0

uniform mat4 uView;
uniform mat4 uProj;
uniform vec3 uRenderOrigin;   // the floating origin: subtracted so render space stays inside float range

out vec2 vUV;    // the quad corner, -1..1, so the fragment stage's radius is in units of the splat's own scale
out vec4 vColor; // colour and opacity, 0..1

float f(int base, int k) { return uintBitsToFloat(words[base + k]); }
float s8(uint w, int byteIdx) { return float(int(bitfieldExtract(w, byteIdx * 8, 8) << 24) >> 24); } // signed byte

void main()
{
    // No vertex attributes: the quad comes from the vertex id (GL_TRIANGLE_STRIP, 4 vertices).
    vec2 corner = vec2(float(gl_VertexID & 1) * 2.0 - 1.0, float(gl_VertexID >> 1) * 2.0 - 1.0);
    int base = int(idx[gl_InstanceID]) * 8; // the sorted splat behind this instance
    vec3 center = vec3(f(base, 0), f(base, 1), f(base, 2)) - uRenderOrigin;
    vec2 scale = vec2(f(base, 3), f(base, 4));
    uint qw8 = words[base + 6];
    vec4 q = vec4(s8(qw8, 0), s8(qw8, 1), s8(qw8, 2), s8(qw8, 3)) / 127.0; // w, x, y, z
    float ql = length(q);
    q = ql > 0.0 ? q / ql : vec4(1.0, 0.0, 0.0, 0.0);
    float w = q.x, x = q.y, y = q.z, z = q.w;
    // Column-major rotation matrix of the unit quaternion.
    mat3 R = mat3(
        1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y + w * z), 2.0 * (x * z - w * y),
        2.0 * (x * y - w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z + w * x),
        2.0 * (x * z + w * y), 2.0 * (y * z - w * x), 1.0 - 2.0 * (x * x + y * y));
    // The quad lies in the splat's local XY plane, rotated into render space (prototype: no per-splat billboarding).
    vec3 offset = R * vec3(corner * scale, 0.0);
    gl_Position = uProj * uView * vec4(center + offset, 1.0);
    vUV = corner;
    uint cw = words[base + 7];
    vColor = vec4(float(cw & 255u), float((cw >> 8) & 255u), float((cw >> 16) & 255u), float(cw >> 24)) / 255.0;
}
