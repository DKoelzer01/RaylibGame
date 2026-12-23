#version 330
// Waterfall sheets and their foam (#540). Like the other world shaders it writes display-encoded colour.
in vec3 fragPosition;
in vec3 fragNormal;
in vec2 fragUV;
in vec4 fragColor;

uniform float time;
uniform vec3 sunDir;      // towards the sun
uniform vec3 ambient;
uniform vec3 strandSun;   // (#5756) S0's strands only: the sun or moon's colour reaching them
uniform vec3 fogColor;
uniform float fogDensity;
uniform vec3 viewPos;
uniform vec4 fogShell;    // atmosphere: centre + outer radius (w = 0: fog the whole distance)

#include "skyphys_haze.glsl" // (#4844) the fog colour of the terrain

out vec4 finalColor;

float hash(vec2 p) { return fract(sin(dot(p, vec2(127.1, 311.7))) * 43758.5453); }
// (#4843) The lattice repeats every 32 cells, so every scroll below is unchanged when the clock wraps
// (kWaterfallClockPeriod, src/engine/animclock.h: check a new scroll rate there).
float cell(vec2 i) { return hash(mod(i, 32.0)); }
float noise(vec2 p) {
    vec2 i = floor(p), f = fract(p);
    vec2 u = f * f * (3.0 - 2.0 * f);
    return mix(mix(cell(i), cell(i + vec2(1, 0)), u.x), mix(cell(i + vec2(0, 1)), cell(i + vec2(1, 1)), u.x), u.y);
}

void main() {
    vec3 n = normalize(fragNormal);
    vec3 v = normalize(viewPos - fragPosition);
    float light = 0.45 + 0.55 * max(dot(n, sunDir), 0.0) + 0.25 * max(dot(-n, sunDir), 0.0); // thin water: lit through
    vec3 water = vec3(0.55, 0.70, 0.78), foam = vec3(0.93, 0.96, 0.98);
    vec3 col;
    float alpha;
    bool strand = fragColor.a > 0.25 && fragColor.a < 0.75; // (#5756) S0's
    if (fragColor.a > 0.25) { // the sheet (a = 1) and S0's strands (a = 0.5)
        // The sheet: streaks running down, faster the further the water has fallen (v grows ~ t^2).
        // The pattern rides on the time water takes to fall this far (thrown at v0, pulled by g), less the clock: a
        // feature then always moves down, faster as it falls. (Scrolling by fallen - time * speed(fallen) ran upwards
        // once the clock grew: the speed term's slope along the sheet outgrew the distance term's.)
        float fallen = max(fragUV.y, 0.0), s = fragColor.r;
        const float v0 = 2.2, g = 9.8;
        float tFall = (sqrt(v0 * v0 + 2.0 * g * fallen) - v0) / g; // s
        float phase = tFall - time * fragColor.b; // b: animated near, a static sheet far away (#612)
        float streak = noise(vec2(fragUV.x * 22.0, phase * 3.0));
        float fine = noise(vec2(fragUV.x * 61.0, phase * 9.0));
        float white = clamp(0.35 + 0.55 * streak + 0.25 * fine + 0.6 * smoothstep(0.75, 1.0, s) + 0.3 * (1.0 - smoothstep(0.0, 0.12, s)), 0.0, 1.0);
        col = mix(water, foam, white);
        float edge = smoothstep(0.0, 0.12, fragUV.x) * smoothstep(1.0, 0.88, fragUV.x);      // ragged-ish banks
        edge *= 0.75 + 0.25 * noise(vec2(fragUV.x * 9.0, phase * 2.0));
        alpha = clamp(0.55 + 0.4 * white, 0.0, 0.95) * edge * smoothstep(0.0, 0.03, s + 0.03);
        if (strand) { // (#5756) more contrast between the streaks; its edges are the geometry's (g), not uv's
            white = clamp(0.1 + 0.8 * streak + 0.4 * (fine - 0.5) + 0.5 * smoothstep(0.75, 1.0, s), 0.0, 1.0);
            col = mix(water, foam, white);
            alpha = 0.75 + 0.25 * white;
        }
    } else {
        // The foam where it lands: churning rings fading out from the middle.
        vec2 c = fragUV - 0.5;
        float r = length(c) * 2.0;
        float churn = noise(c * 9.0 + vec2(time * 0.7, -time * 0.5)) * 0.6 + noise(c * 23.0 - time * 1.3) * 0.4;
        col = foam;
        alpha = (1.0 - smoothstep(0.35, 1.0, r)) * (0.45 + 0.5 * churn) * 0.85;
    }
    // (#4859) Light and fog mix in linear (ambient, fogColor). light is a display factor: decoded like the constants.
    vec3 lit = ambient + vec3(pow(light, 2.2));
    if (strand) lit = ambient + strandSun * (0.45 + 0.55 * abs(dot(n, sunDir))); // (#5756) no floor: dark at night
    col = pow(col, vec3(2.2)) * lit;
    col = min(col, vec3(1.5)); // 1.2 on screen
    float dist = length(viewPos - fragPosition);
    float fogDist = dist; // (#4844) only the part of the view ray inside the air
    if (fogShell.w > 0.0) {
        vec3 rd = (fragPosition - viewPos) / max(dist, 1e-3);
        vec3 oc = viewPos - fogShell.xyz;
        float b = dot(oc, rd), cc = dot(oc, oc) - fogShell.w * fogShell.w, disc = b * b - cc;
        float t0 = disc > 0.0 ? -b - sqrt(disc) : 0.0, t1 = disc > 0.0 ? -b + sqrt(disc) : 0.0;
        fogDist = max(0.0, min(t1, fogDist) - max(t0, 0.0));
    }
    vec3 fogColor = SkyPhysFog(fragPosition, viewPos, fogColor); // (#4844) the terrain's: shadows the uniform from here
    float fogF = 1.0 - exp(-fogDist * fogDensity);
    col = mix(col, fogColor, clamp(fogF, 0.0, 1.0));
    finalColor = vec4(pow(max(col, vec3(0.0)), vec3(1.0 / 2.2)), alpha * fragColor.g); // g: fades in from the far range (#612)
}
