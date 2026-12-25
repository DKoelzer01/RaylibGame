#version 330
// Waterfall sheets and their foam (#540). Like the other world shaders it writes display-encoded colour.
in vec3 fragPosition;
in vec3 fragNormal;
in vec2 fragUV;
in vec4 fragColor;

uniform float time;
uniform vec3 sunDir;      // towards the sun
uniform vec3 ambient;
uniform vec3 fogColor;
uniform float fogDensity;
uniform vec3 viewPos;
uniform vec4 fogShell;    // atmosphere: centre + outer radius (w = 0: fog the whole distance)
// (#6014) 1: S0's sheets, which lie over water that water.fs draws as the river's (s0surface.h): they fade in and turn
// white with the metres fallen, sooner where thin. Then fragColor.b is 0 .. 1 from one side of the sheet to the other, not
// the animation, fragUV.x is metres across and, on the sheet, fragColor.a * 255 - 128 is its width in metres (mod 32) plus
// 32 * the lip's depth (0 .. 3). Its foam is a band along the
// foot: uv = metres along the foot and metres out from the band's inner edge, b fades the band's two ends.
uniform int s0Sheet;

#include "skyphys_haze.glsl" // (#4844) the fog colour of the terrain

out vec4 finalColor;

// (#6038) An integer hash, the same on every GPU. p is in [0, 32) (cell).
float hash(vec2 p)
{
    uvec2 c = uvec2(p);
    uint h = c.x * 73856093u ^ c.y * 19349663u;
    h = (h ^ (h >> 13u)) * 1274126177u;
    return float((h ^ (h >> 16u)) >> 8u) / 16777216.0;
}
// (#4843) The lattice repeats every 32 cells, so every scroll below is unchanged when the clock wraps
// (kWaterfallClockPeriod, src/engine/animclock.h: check a new scroll rate there).
float cell(vec2 i) { return hash(mod(i + 0.5, 32.0)); }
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
    if (fragColor.a > 0.5) {
        // The sheet: streaks running down, faster the further the water has fallen (v grows ~ t^2).
        // The pattern rides on the time water takes to fall this far (thrown at v0, pulled by g), less the clock: a
        // feature then always moves down, faster as it falls. (Scrolling by fallen - time * speed(fallen) ran upwards
        // once the clock grew: the speed term's slope along the sheet outgrew the distance term's.)
        float fallen = max(fragUV.y, 0.0), s = fragColor.r;
        const float v0 = 2.2, g = 9.8;
        float tFall = (sqrt(v0 * v0 + 2.0 * g * fallen) - v0) / g; // s
        float anim = s0Sheet != 0 ? 1.0 : fragColor.b;
        float phase = tFall - time * anim; // b: animated near, a static sheet far away (#612)
        float across = s0Sheet != 0 ? fragUV.x * 0.08 : fragUV.x; // S0's in metres: strands about 0.5 m wide
        float streak = noise(vec2(across * 22.0, phase * 3.0));
        float fine = noise(vec2(across * 61.0, phase * 9.0));
        float white, fadeIn, turned = 1.0, low = 0.0;
        if (s0Sheet != 0) {
            float code = floor(fragColor.a * 255.0 - 127.5);
            float turnM = mix(0.8, 2.5, floor(code / 32.0) / 3.0); // GUESS: metres fallen until fully there
            turned = smoothstep(0.0, turnM, fallen);
            // (#6014) smooth and green at the lip, broken and white towards the foot
            low = smoothstep(0.1, 0.8, s);
            white = turned * clamp(mix(0.08, 0.7, low) + (0.6 * streak + 0.3 * fine - 0.45) * mix(0.05, 1.0, low) +
                                   0.4 * smoothstep(0.75, 1.0, s), 0.0, 1.0);
            fadeIn = turned;
        } else {
            white = clamp(0.35 + 0.55 * streak + 0.25 * fine + 0.6 * smoothstep(0.75, 1.0, s) + 0.3 * (1.0 - smoothstep(0.0, 0.12, s)), 0.0, 1.0);
            fadeIn = smoothstep(0.0, 0.03, s + 0.03);
        }
        if (s0Sheet != 0) water = mix(vec3(0.33, 0.60, 0.55), water, low);
        col = mix(water, foam, white);
        if (s0Sheet != 0) {
            // (#6014) a body of water in strands, darker between them, its sides torn: the edge stands in by up to about
            // a tenth of the width, different at each height and on each side, and thins out towards it
            float width = mod(floor(fragColor.a * 255.0 - 127.5), 32.0);
            float side = min(fragColor.b, 1.0 - fragColor.b) * width;
            float which = fragColor.b > 0.5 ? 13.0 : 0.0;
            // long soft tongues: slow down the fall, the finer part slanted so that no tear lies level
            float fray = turned * clamp(width, 3.0, 20.0) * (0.09 * smoothstep(0.2, 0.8, noise(vec2(which, fallen * 0.9))) * 0.5 +
                                                            0.025 * smoothstep(0.2, 0.8, noise(vec2(which + 5.0 + side * 1.1, fallen * 1.8 - side * 1.3))));
            float strand = smoothstep(0.25, 0.75, streak);
            col *= mix(1.0, 0.82 + 0.18 * strand, turned * low);
            float thin = mix(1.0, mix(0.3, 1.0, smoothstep(0.0, 0.12 * clamp(width, 3.0, 20.0), side - fray)), turned);
            alpha = clamp(0.62 + 0.25 * white + 0.12 * strand * low, 0.0, 0.97) * smoothstep(fray, fray + 0.12, side + 0.05) * thin;
            // a few loose strands falling just outside the torn edge, each a thin wandering thread that breaks up
            float lane = fray * 0.45 + 0.25 * (noise(vec2(which + 9.0, fallen * 1.6)) - 0.5);
            float loose = turned * (1.0 - smoothstep(0.03, 0.12, abs(side - lane))) * step(0.3, fray - lane) *
                          smoothstep(0.45, 0.75, noise(vec2(which + 3.0, phase * 2.5)));
            col = mix(col, foam, loose);
            alpha = max(alpha, 0.6 * loose) * fadeIn;
        } else {
            float edge = smoothstep(0.0, 0.12, fragUV.x) * smoothstep(1.0, 0.88, fragUV.x);      // ragged-ish banks
            edge *= 0.75 + 0.25 * noise(vec2(fragUV.x * 9.0, phase * 2.0));
            alpha = clamp(0.55 + 0.4 * white, 0.0, 0.95) * edge * fadeIn;
        }
    } else if (s0Sheet != 0 && fragColor.r > 0.5) {
        // (#6014) The boil standing against the foot: uv.y 0 at the pool, 1 on the sheet; its top edge is ragged.
        float u = fragUV.x, h = fragUV.y;
        float top = 0.25 + 0.7 * noise(vec2(u * 1.6, time * 1.5)) + 0.3 * (noise(vec2(u * 5.0, -time * 2.0)) - 0.5);
        float churn = 0.6 * noise(vec2(u * 3.0, h * 2.0 - time * 1.8)) + 0.4 * noise(vec2(u * 8.0, h * 6.0 - time * 3.0));
        alpha = (1.0 - smoothstep(0.35 * top, top, h)) * smoothstep(0.15, 0.6, churn + 0.3 * (1.0 - h)) *
                smoothstep(0.0, 0.2, h) * fragColor.b * 0.95;
        col = mix(water, foam, 0.6 + 0.4 * churn);
    } else if (s0Sheet != 0) {
        // (#6014) The churned band where S0's sheet lands: solid at the foot line (0.35 m out from the inner edge),
        // 1 to 2 m wide, uneven, breaking up and fading outwards.
        float u = fragUV.x, d = fragUV.y - 0.35;
        float reach = 1.3 + 1.2 * noise(vec2(u * 0.9, time * 0.4)) + 0.6 * (noise(vec2(u * 2.7, -time * 0.7)) - 0.5);
        float churn = 0.6 * noise(vec2(u * 3.0 + time * 0.3, d * 3.0 - time * 1.6)) + 0.4 * noise(vec2(u * 8.0, d * 8.0 - time * 3.0));
        float dens = 1.0 - smoothstep(0.45 * reach, reach, d);
        alpha = dens * smoothstep(0.2, 0.55, churn + 0.45 * dens - 0.15);
        alpha = max(alpha, 0.9 * (1.0 - smoothstep(0.1, 0.25 + 0.3 * churn, abs(d))));
        alpha *= smoothstep(-0.35, -0.1, d) * fragColor.b * 0.95;
        col = mix(water, foam, 0.55 + 0.45 * churn);
    } else {
        // The foam where it lands: churning rings fading out from the middle.
        vec2 c = fragUV - 0.5;
        float r = length(c) * 2.0;
        float churn = noise(c * 9.0 + vec2(time * 0.7, -time * 0.5)) * 0.6 + noise(c * 23.0 - time * 1.3) * 0.4;
        col = foam;
        alpha = (1.0 - smoothstep(0.35, 1.0, r)) * (0.45 + 0.5 * churn) * 0.85;
    }
    // (#4859) Light and fog mix in linear (ambient, fogColor). light is a display factor: decoded like the constants.
    col = pow(col, vec3(2.2)) * (ambient + vec3(pow(light, 2.2)));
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
