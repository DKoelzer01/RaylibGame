#version 430

// Gaussian splat prototype (#3834 step 2, Splat in src/engine/splat.h): one instanced screen-facing quad per splat.
// The C++ side uploads the Splat vector verbatim (32 bytes each: four floats of position and scale, the rotation
// quaternion as int8_t scaled by 127, the colour and opacity as uint8_t). Binding 21 is free: 0-15 are the compute
// passes' buffers, 20 is art.vs's Joints. Scalars only, each with its own offset: std430 would pad a vec3 member.
layout(std430, binding = 21) readonly buffer Splats {
    layout(offset = 0)  float px, py, pz;   // position, metres, relative to the render origin
    layout(offset = 12) float sx, sy, sz;   // scale, metres (the Gaussian's sigma per axis)
    layout(offset = 24) int8_t qw, qx, qy, qz; // rotation, normalised and round(c * 127)
    layout(offset = 28) uint8_t r, g, b;    // base colour 0..255
    layout(offset = 31) uint8_t opacity;    // alpha 0..255
};

uniform mat4 uView;
uniform mat4 uProj;
uniform vec3 uRenderOrigin;   // the floating origin: subtracted so render space stays inside float range

out vec2 vUV;    // the quad corner, -1..1, so the fragment stage's radius is in units of the splat's own scale
out vec4 vColor; // premultiplied colour and opacity, 0..1

void main()
{
    // No vertex attributes: the quad comes from the vertex id (GL_TRIANGLE_STRIP, 4 vertices).
    vec2 corner = vec2(float(gl_VertexID & 1) * 2.0 - 1.0, float(gl_VertexID >> 1) * 2.0 - 1.0);
    int i = gl_InstanceID;
    vec4 q = vec4(float(Splats.qw[i]), float(Splats.qx[i]), float(Splats.qy[i]), float(Splats.qz[i])) / 127.0;
    float x = 1.0 - 2.0 * (q.y * q.y + q.z * q.z), y = 2.0 * (q.x * q.y - q.w * q.z);
    float z = 2.0 * (q.x * q.z + q.w * q.y), w = 2.0 * (q.x * q.w - q.y * q.z);
    float v = 2.0 * (q.y * q.w + q.x * q.z), u = 2.0 * (q.z * q.w - q.x * q.y);
    mat3 R = mat3(
        1.0 - (y + u), x + v - (z + w), x - v + (z + w),
        x - v - (z + w), 1.0 - (x + y), y + v - (u + w),
        x + v + (z + w), y - v - (u + w), 1.0 - (u + z));
    vec3 local = R * vec3(corner * vec2(Splats.sx[i], Splats.sy[i]), 0.0);
    // Render-space billboard: the view matrix's right and up columns are the camera's axes in render space.
    vec3 right = vec3(uView[0][0], uView[1][0], uView[2][0]);
    vec3 up = vec3(uView[0][1], uView[1][1], uView[2][1]);
    vec3 center = vec3(Splats.px[i], Splats.py[i], Splats.pz[i]) - uRenderOrigin;
    gl_Position = uProj * uView * vec4(center + right * local.x + up * local.y, 1.0);
    vUV = corner;
    vColor = vec4(vec3(float(Splats.r[i]), float(Splats.g[i]), float(Splats.b[i])) / 255.0, float(Splats.opacity[i]) / 255.0);
}
