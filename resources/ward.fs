#version 330
// Ward domes (#2776, src/space/wardfx.cpp). Drawn additive with no depth write, both faces: a bubble whose rim glows
// (fresnel), with a faint drifting lattice, ripples running out from hits, fading out where it meets the ground.
in vec3 fragWorld;
in vec3 fragNormal;
in vec3 fragDir;

uniform vec4 wardColour;  // rgb 0..1
uniform vec3 wardUp;      // the ground's up, the ward's axes
uniform vec3 viewPos;     // render space
uniform vec4 hits[4];     // xyz: the hit's direction times the ripple's strength (0: none); w: the angle its ring has run (rad)
uniform float time;       // game seconds

out vec4 finalColor;

void main() {
    vec3 v = normalize(viewPos - fragWorld);
    float ndv = abs(dot(normalize(fragNormal), v));
    float fres = pow(1.0 - ndv, 3.0);

    // A faint lattice of latitude and longitude lines drifting slowly round the up axis.
    vec3 side = normalize(abs(wardUp.y) < 0.9 ? cross(wardUp, vec3(0.0, 1.0, 0.0)) : cross(wardUp, vec3(1.0, 0.0, 0.0)));
    vec3 fwd = cross(wardUp, side);
    float h = dot(fragDir, wardUp);
    float lon = atan(dot(fragDir, fwd), dot(fragDir, side)) + 0.05 * time;
    float lat = asin(clamp(h, -1.0, 1.0));
    float lines = max(smoothstep(0.93, 1.0, abs(cos(lon * 9.0))), smoothstep(0.93, 1.0, abs(cos(lat * 9.0))));

    // Ripples: a ring at angle w from each hit point, fading with the ripple's strength.
    float ripple = 0.0;
    for (int i = 0; i < 4; ++i) {
        float s = length(hits[i].xyz);
        if (s < 1e-4) continue;
        float ang = acos(clamp(dot(fragDir, hits[i].xyz / s), -1.0, 1.0));
        float d = (ang - hits[i].w) / 0.14;
        ripple += s * exp(-d * d) + s * 0.6 * exp(-ang * ang / 0.02) * step(hits[i].w, 0.6); // the ring, and a flash at the hit
    }

    // Fades out towards the ground (the plane through its centre) so it meets it with no hard rim.
    float ground = smoothstep(0.0, 0.22, h);
    float a = (0.05 + 0.5 * fres + 0.12 * lines * (0.4 + fres) + 0.9 * ripple) * ground;
    finalColor = vec4(wardColour.rgb * a, a);
}
