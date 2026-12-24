#version 430

// (#6033) The thickness pass, half size, additive: no sort. out0: thickness, thickness * whiteness, thickness * depth;
// out1: thickness * normal (view space).
in vec2 vUV;
in float vPeakM;
in float vWhite;
in float vDepth;
flat in vec3 vAlong;
flat in vec3 vAcross;

uniform sampler2D uSceneDepth; // full size
uniform int uReverseZ;

layout(location = 0) out vec4 out0;
layout(location = 1) out vec4 out1;

void main() {
    float r2 = dot(vUV, vUV);
    if (r2 > 1.0) discard;
    float behind = texelFetch(uSceneDepth, ivec2(gl_FragCoord.xy * 2.0), 0).r;
    if (uReverseZ == 1 ? gl_FragCoord.z < behind : gl_FragCoord.z > behind) discard;
    float t = vPeakM * exp(-4.0 * r2);
    vec3 n = vAcross * vUV.x + vAlong * vUV.y + vec3(0.0, 0.0, sqrt(1.0 - r2));
    out0 = vec4(t, t * vWhite, t * vDepth, 0.0);
    out1 = vec4(n * t, 0.0);
}
