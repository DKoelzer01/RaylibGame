#version 330
// Waterfall sheets and their foam (#540). Like the other world shaders it writes display-encoded colour.
in vec3 fragPosition;
in vec3 fragNormal;
in vec2 fragUV;
in vec4 fragColor;
in vec2 fragFlow;     // (#6033) trial sheets: the lip column's depth (m) and speed (m/s)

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
// (#6033) 1: the trial's S0 sheets (RAYLIBGAME_FALL_TRIAL): fragUV.y is metres fallen, below 0 metres before the lip.
uniform int fallTrial;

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

// (#6033) The trial's noise: noise()'s values from a 32 x 32 texture of the same lattice (space/waterfalls.cpp), one
// fetch in place of four hashes: the trial reads nine octaves a pixel (the UHD 630's budget).
uniform sampler2D fallNoise;
float tnoise(vec2 p) {
    vec2 i = floor(p), f = fract(p);
    return textureLod(fallNoise, (mod(i, 32.0) + f * f * (3.0 - 2.0 * f) + 0.5) / 32.0, 0.0).r;
}

// (#6033) The trial's sheet: white streams with gaps. The noise is read at the time the water at a point left the lip,
// t - sqrt(2 * drop / g), and at its place across, so clumps and gaps speed up and stretch on the way down. S0's flow
// per metre of lip (depth * speed) sets how much of the width is water. Returns opacity; white: 0 green .. 1 foam.
float trialSheet(out float white)
{
    if (fallTrial == 2) { white = 0.6; return 0.85; } // scratch only: the cost floor, no pattern
    const float g = 9.81, h0 = 0.12; // h0: a little entry speed, so that the pattern is not infinitely short at the lip
    float speed = max(fragFlow.y, 0.6), q = fragFlow.x * speed;
    float supply = q / (q + 0.25); // GUESS: the S0 spot's fall has q 0.15 (sides) to 0.7 m^2/s (middle)
    float fallen = max(fragUV.y, 0.0), before = max(-fragUV.y, 0.0);
    float drop = sqrt(2.0 * (fallen + h0) / g) - sqrt(2.0 * h0 / g) - before / speed; // the time since the lip
    // across, bent by two slow noises: uneven spacing, and no repeat of the noise's 32 cells over a wide lip
    float x = fragUV.x + 1.8 * (tnoise(vec2(fragUV.x * 0.17 + 5.0, 0.5)) - 0.5) + 0.7 * (tnoise(vec2(fragUV.x * 0.53, 9.5)) - 0.5);
    float own = tnoise(vec2(x * 0.9 + 23.0, 4.5));                         // a stream's own speed and brightness
    float p = drop * (0.7 + 0.6 * own) - time;                            // the release time
    x += 0.35 * (tnoise(vec2(x * 0.9, p * 2.0)) - 0.5) * smoothstep(0.0, 3.0, fallen);
    float broad = tnoise(vec2(x * 0.45 + 11.0, 0.5));                      // a few broad streams: they stay put
    float thin = tnoise(vec2(x * 2.7 + 2.0, p));                           // many thin ones: they come and go
    float big = tnoise(vec2(x * 1.1, p * 3.0));                            // gaps that open and close on the way down
    float mid = tnoise(vec2(x * 3.2 + 7.0, p * 6.0));
    float fine = tnoise(vec2(x * 11.0 + 3.0, p * 13.0));
    float d = 0.30 * broad + 0.20 * thin + 0.20 * big + 0.18 * mid + 0.12 * fine;
    float width = mod(floor(fragColor.a * 255.0 - 127.5), 32.0);
    float side = min(fragColor.b, 1.0 - fragColor.b) * width;
    // the share of water: whole at the lip, breaking up below it, thinner at the sides
    // (a weak flow: a high threshold, so only the strongest streams, and no whole curtain at the lip either)
    float th = mix(0.74, 0.31, supply) - 0.14 * supply * (1.0 - smoothstep(0.0, 1.2, fallen)) + 0.05 * smoothstep(1.0, 5.0, fallen) +
               0.22 * (1.0 - smoothstep(0.0, clamp(0.12 * width, 0.3, 1.2), side));
    float body = smoothstep(th - 0.09, th + 0.04, d);
    float low = smoothstep(0.0, 4.0, fallen);
    float lipW = smoothstep(-1.0, 0.2, fragUV.y);                          // white from the last metre before the lip
    white = lipW * mix(0.35, 1.0, supply) *
            clamp(0.45 + 0.3 * low + 1.3 * (d - th - 0.05) + 0.7 * (fine - 0.5) + 0.4 * (mid - 0.5) + 0.6 * (own - 0.5), 0.05, 1.0);
    float a = body * mix(0.78, 0.97, white) * mix(0.7, 1.0, supply);
    a = max(a, 0.4 * supply * smoothstep(th - 0.2, th, d) * (0.4 + fine)); // loose water at a stream's edge
    // before the lip only the white lies on the river, which is drawn there
    a *= mix(smoothstep(-1.0, -0.1, fragUV.y) * white, 1.0, smoothstep(-0.05, 0.35, fragUV.y));
    return a * smoothstep(0.0, 0.08, side);
}

void main() {
    vec3 n = normalize(fragNormal);
    vec3 v = normalize(viewPos - fragPosition);
    float light = 0.45 + 0.55 * max(dot(n, sunDir), 0.0) + 0.25 * max(dot(-n, sunDir), 0.0); // thin water: lit through
    vec3 water = vec3(0.55, 0.70, 0.78), foam = vec3(0.93, 0.96, 0.98);
    vec3 col;
    float alpha;
    if (fallTrial != 0 && s0Sheet != 0 && fragColor.a > 0.5) {
        float white;
        alpha = trialSheet(white);
        if (alpha < 0.004) discard; // a gap: no light, fog or blend
        col = mix(mix(vec3(0.33, 0.55, 0.52), water, smoothstep(0.0, 1.5, fragUV.y)), foam, white);
        light = max(light, mix(light, 0.85, white)); // GUESS: aerated water scatters the sky's light: bright in shade too
    } else if (fragColor.a > 0.5) {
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
            // (#6014) a body of water in strands, darker between them. Its sides are cut ragged here, in the outer
            // part of the width only (the geometry is straight): noise over metres from the edge and the fall time, so the
            // holes ride down with the water. More is cut and it is thinner outwards. No colour of its own at the cut.
            float width = mod(floor(fragColor.a * 255.0 - 127.5), 32.0);
            float side = min(fragColor.b, 1.0 - fragColor.b) * width;
            float which = fragColor.b > 0.5 ? 13.0 : 0.0;
            float zone = clamp(0.09 * width, 0.3, 1.5); // GUESS: m, where the cut happens
            float out01 = side / zone;                  // 0 at the edge, 1 where the whole sheet begins
            float holes = 0.65 * noise(vec2(which + side * 2.3, phase * 3.0)) + 0.35 * noise(vec2(which + 5.0 + side * 6.0, phase * 9.0));
            float cut = smoothstep(-0.12, 0.12, 1.5 * out01 - 0.1 - smoothstep(0.2, 0.8, holes)) * smoothstep(0.0, 0.08, side);
            float strand = smoothstep(0.25, 0.75, streak);
            col *= mix(1.0, 0.82 + 0.18 * strand, turned * low);
            alpha = clamp(0.62 + 0.25 * white + 0.12 * strand * low, 0.0, 0.97) * fadeIn;
            // what is left of the outer part is dense water, so that the holes read, and thinner towards the edge; it also
            // covers the edge of the water drawn under the sheet (s0surface.h)
            float dense = mix(max(alpha, 0.82 * fadeIn), alpha, smoothstep(0.7, 1.8, out01));
            alpha = mix(alpha, dense * cut * mix(0.65, 1.0, smoothstep(0.0, 1.0, out01)), turned); // the lip follows the river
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
