#version 430

// (#5000) One camera-facing quad per spark splat (src/engine/splatfx.h); the fragment stage is splat.fs.
struct Spark { vec4 posAge; vec4 velLife; float size; float groundR; uint color; uint body; };
layout(std430, binding = 25) readonly buffer Sparks { Spark sparks[]; };

uniform mat4 uView;
uniform mat4 uProj;
uniform mat4 uBody[8]; // body-local -> render space

out vec2 vUV;
out vec4 vColor;

void main()
{
    Spark s = sparks[gl_InstanceID];
    vec2 corner = vec2(float(gl_VertexID & 1) * 2.0 - 1.0, float(gl_VertexID >> 1) * 2.0 - 1.0);
    vUV = corner;
    vColor = vec4(0.0);
    gl_Position = vec4(0.0, 0.0, 0.0, 1.0); // a dead spark: a point, no fragments
    if (s.posAge.w >= s.velLife.w) return;
    vec4 view = uView * (uBody[s.body] * vec4(s.posAge.xyz, 1.0));
    float lo = 0.25 + 0.5 * s.size; // fades out near the eye, as Particles_NearFade
    float fade = smoothstep(lo, lo + 0.6, length(view.xyz));
    vColor = unpackUnorm4x8(s.color);
    vColor.a *= (1.0 - s.posAge.w / s.velLife.w) * fade;
    view.xy += corner * (0.5 * s.size);
    gl_Position = uProj * view;
}
