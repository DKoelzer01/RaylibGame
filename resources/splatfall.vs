#version 430

// (#6033) One camera-facing quad per point of the splat falls, stretched along its motion, into the thickness pass.
struct Point { vec4 posAge; vec4 velFilm; vec4 face; vec4 lip; };
layout(std430, binding = 26) readonly buffer Points { Point points[]; };

uniform mat4 uView;      // render space -> view
uniform mat4 uProj;
uniform mat4 uBox;       // box frame -> render space
uniform float uVolume;   // water per point, m^3
uniform float uStretchS; // the trail's length in seconds of motion
uniform float uTime;     // s, wrapped

// Smooth value noise 0..1.
float hash(vec2 c) { vec3 p = fract(c.xyx * 0.1031); p += dot(p, p.yzx + 33.33); return fract((p.x + p.y) * p.z); } // no sin: vendors differ (#6038)
float noise(vec2 x) {
    vec2 c = floor(x), f = smoothstep(0.0, 1.0, x - c);
    return mix(mix(hash(c), hash(c + vec2(1, 0)), f.x), mix(hash(c + vec2(0, 1)), hash(c + vec2(1, 1)), f.x), f.y);
}

out vec2 vUV;
out float vPeakM;  // thickness in the middle, m
out float vWhite;
out float vDepth;  // view depth, m
flat out vec3 vAlong, vAcross; // view space

void main() {
    Point p = points[gl_InstanceID];
    vec2 corner = vec2(float(gl_VertexID & 1) * 2.0 - 1.0, float(gl_VertexID >> 1) * 2.0 - 1.0);
    vUV = corner; vPeakM = 0.0; vWhite = 0.0; vDepth = 0.0;
    vAlong = vec3(0.0, 1.0, 0.0); vAcross = vec3(1.0, 0.0, 0.0);
    gl_Position = vec4(2.0, 2.0, 2.0, 1.0); // dead: clipped
    if (p.posAge.w < 0.0) return;
    vec3 view = (uView * (uBox * vec4(p.posAge.xyz, 1.0))).xyz;
    vec3 vel = mat3(uView) * (mat3(uBox) * p.velFilm.xyz);
    bool spray = p.velFilm.w < 0.0; // thrown up at the foot: wider, thinner, white
    float r = p.lip.z * (spray ? 2.5 : 1.0), speed = length(vel);
    vec2 v2 = vel.xy;
    float len = length(v2);
    vec2 along = len > 1e-4 ? v2 / len : vec2(0.0, 1.0);
    float half_ = r + 0.5 * len * uStretchS;
    vAlong = vec3(along, 0.0);
    vAcross = vec3(along.y, -along.x, 0.0);
    // exp(-4 rho^2) over an ellipse of half axes (half_, r) integrates to about pi * half_ * r / 4
    float fadeIn = smoothstep(0.0, 0.12, p.posAge.w) * smoothstep(0.3, 0.9, length(view));
    vPeakM = uVolume * 4.0 / (3.14159265 * half_ * r) * fadeIn;
    float fallen = max(0.0, p.lip.w - p.posAge.z);
    vWhite = smoothstep(0.2, 2.5, fallen) * smoothstep(1.5, 6.0, speed);
    // Strands and clumps: thickness and white vary across the lip and with the moment a parcel left it, so they fall with it.
    float across = dot(p.posAge.xy, vec2(-p.face.y, p.face.x));
    float born = uTime - p.posAge.w;
    float clump = 0.65 * noise(vec2(across * 3.0, born * 3.0)) + 0.35 * noise(vec2(across * 9.0, born * 8.0));
    float broken = smoothstep(0.2, 3.0, fallen);
    vPeakM *= mix(1.0, 3.0 * clump * clump + 0.15, 0.4 + 0.6 * broken);
    vWhite = clamp(vWhite * (0.3 + 1.6 * clump) + 0.5 * broken * smoothstep(0.55, 0.8, clump), 0.0, 1.0);
    if (spray) { vPeakM *= 0.6; vWhite = 1.0; }
    view.xy += vAlong.xy * (corner.y * half_) + vAcross.xy * (corner.x * r);
    vDepth = -view.z;
    gl_Position = uProj * vec4(view, 1.0);
}
