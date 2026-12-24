#version 430

// (#6033) One camera-facing quad per point of the splat falls, stretched along its motion, into the thickness pass.
struct Point { vec4 posAge; vec4 velFilm; vec4 face; vec4 lip; };
layout(std430, binding = 26) readonly buffer Points { Point points[]; };

uniform mat4 uView;      // render space -> view
uniform mat4 uProj;
uniform mat4 uBox;       // box frame -> render space
uniform float uVolume;   // water per point, m^3
uniform float uStretchS; // the trail's length in seconds of motion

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
    float r = p.lip.z, speed = length(vel);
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
    vWhite = smoothstep(0.3, 4.0, fallen) * smoothstep(1.5, 6.0, speed);
    view.xy += vAlong.xy * (corner.y * half_) + vAcross.xy * (corner.x * r);
    vDepth = -view.z;
    gl_Position = uProj * vec4(view, 1.0);
}
