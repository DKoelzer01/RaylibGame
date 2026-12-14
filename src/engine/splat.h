#pragma once
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

// One Gaussian splat for the prototype renderer (#3834): 32 bytes, scalar layout, no
// padding, uploaded verbatim to an SSBO. Position is relative to the render origin;
// the renderer subtracts world.renderOrigin at draw time (these are local floats).
struct Splat {
    float px, py, pz;        // position, metres, relative to the render origin
    float sx, sy, sz;        // scale, metres (exp() of the PLY log-space scale_*)
    int8_t qw, qx, qy, qz;   // rotation quaternion, normalised then round(c * 127)
    uint8_t r, g, b;         // base colour 0..255: clamp(0.5 + 0.28209479f * f_dc_i) * 255
    uint8_t opacity;         // alpha 0..255: sigmoid of the PLY logit opacity, * 255
};
static_assert(sizeof(Splat) == 32, "Splat must stay 32 bytes (SSBO stride)");

// Parses a binary little-endian PLY held in memory (implemented in splat.cpp).
// Needs an element vertex with float or double properties x, y, z, scale_0..2,
// rot_0..3 (order w,x,y,z), f_dc_0..2, opacity; other typed properties are skipped.
// Returns true and fills out on success; on failure returns false, leaves out empty
// and, when err is non-null, writes the reason there.
bool SplatPLYLoad(const void* bytes, size_t byteCount, std::vector<Splat>& out, std::string* err);
