#version 330
// Waterfall sheets and their foam (#540). Like the other world shaders it writes display-encoded colour.
in vec3 fragPosition;
in vec3 fragNormal;
in vec2 fragUV;
in vec4 fragColor;
in vec2 fragFlow;     // (#6033) trial sheets: the lip column's depth (m; below 0: the old look) and speed (m/s)
in vec4 trialFog;     // (#6033) from waterfall.vs
in vec4 trialLight;   // from waterfall.vs
in float daylight;    // from waterfall.vs: 1 by day, 0 at night

uniform float time;
uniform vec3 sunDir;      // towards the sun (the moon's light at night)
uniform vec3 realSun;     // towards the real sun
uniform vec3 bodyCentre;  // the drawn body's render-space centre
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

// (#6033) The trial's noise, baked (space/waterfalls.cpp, which has the same three sizes). fallTile, 32 m across by 8 s of
// release time: r the streams and gaps that travel down, a narrow long streaks. fallRow, over 128 m of lip: r the tile's
// sideways bend, g a stream's own speed and brightness, b the broad streams.
uniform sampler2D fallTile;
uniform sampler2D fallRow;

// (#6033) The trial's sheet: white streams with gaps. The noise is read at the time the water at a point left the lip,
// t - sqrt(2 * drop / g), and at its place across, so clumps and gaps speed up and stretch on the way down. S0's flow
// per metre of lip (depth * speed) sets how much of the width is white streams, up to about 0.6 m^2/s; more water than
// that fills the gaps between them with clear dark water instead. Returns opacity; white: 0 green .. 1 foam. onset: metres
// fallen, ragged by the pattern (nothing begins on a straight line); d: the streams' pattern; streak: the fine one.
// Close up (trialLight.z) there is also a fine grain that breaks the streams up (grain, -0.5 .. 0.5), and behind them a
// second, dimmer layer (back) with a shadow round each front stream (shade): depth between the streams.
float trialSheet(out float white, out float onset, out float d, out float streak, out float grain, out float back,
                 out float shade)
{
    const float g = 9.81, h0 = 0.12; // h0: a little entry speed, so that the pattern is not infinitely short at the lip
    float speed = max(abs(fragFlow.y), 0.6), q = fragFlow.x * speed;
    float supply = min(q / (q + 0.25), 0.7); // GUESS: the S0 spot's fall has q 0.15 (sides) to 0.7 m^2/s (middle)
    float fallen = max(fragUV.y, 0.0), before = max(-fragUV.y, 0.0);
    float drop = sqrt(2.0 * (fallen + h0) / g) - sqrt(2.0 * h0 / g) - before / speed; // the time since the lip
    // across, bent by a slow noise: uneven spacing, and no repeat of the tile over a wide lip
    float x = fragUV.x + 2.5 * (textureLod(fallRow, vec2(fragUV.x / 128.0, 0.5), 0.0).r - 0.5);
    vec4 along = textureLod(fallRow, vec2(x / 128.0, 0.5), 0.0);
    float own = along.g, broad = along.b;                 // broad: a few wide streams, which stay put
    float p = drop * (0.7 + 0.6 * own) - time;            // the release time
    vec2 moving = texture(fallTile, vec2(x / 32.0, p / 8.0)).ra;
    streak = moving.y;
    float detail = (streak - 0.5) * 1.2;
    d = 0.30 * broad + 0.70 * moving.x + 0.30 * detail; // detail: stringy edges, torn gaps
    // the close-up detail, nothing of it far off. The time's factors are whole, so the clock still wraps (#4843)
    float near = trialLight.z;
    vec2 fine = texture(fallTile, vec2(x * 3.7 / 32.0 + 0.37, p * 4.0 / 8.0)).ra;
    vec2 behind = texture(fallTile, vec2((x + trialLight.w) * 1.7 / 32.0 + 0.61, (drop * 0.6 - time) / 8.0 + 0.5)).ra;
    grain = near * (fine.x - 0.5 + 0.6 * (fine.y - 0.5));
    d += 0.22 * grain * smoothstep(0.2, 2.5, fallen); // more broken the further it falls
    back = near * smoothstep(0.44, 0.62, behind.x + 0.25 * (behind.y - 0.5) + 0.3 * grain);
    onset = fragUV.y + 0.9 * (moving.x - 0.5) + 0.3 * detail;
    float width = mod(floor(fragColor.a * 255.0 - 127.5), 32.0);
    float side = min(fragColor.b, 1.0 - fragColor.b) * width;
    // the share of water: breaking up below the lip, thinner at the sides
    // (a weak flow: a high threshold, so only the strongest streams)
    float th = mix(0.74, 0.31, supply) + 0.05 * smoothstep(1.0, 5.0, fallen) +
               0.22 * (1.0 - smoothstep(0.0, clamp(0.12 * width, 0.3, 1.2), side));
    float strong = smoothstep(0.5, 1.8, q); // GUESS: a strong flow keeps room for clear water between its streams
    th += 0.07 * strong * smoothstep(0.0, 1.2, fallen);
    float body = smoothstep(th - 0.09 - 0.03 * near, th + 0.04 + 0.08 * near, d); // close up: a soft round edge
    shade = near * smoothstep(th - 0.24, th - 0.04, d) * (1.0 - body);
    float low = smoothstep(0.0, 4.0, fallen);
    float lipW = smoothstep(-1.0, 0.2, fragUV.y);                          // white from the last metre before the lip
    white = lipW * mix(0.35, 1.0, supply) *
            clamp(0.45 + 0.3 * low + (1.3 + 1.2 * near) * (d - th - 0.05) + 0.6 * detail + 0.6 * (own - 0.5), 0.05, 1.0) *
            clamp(0.5 + 1.0 * streak + 0.9 * grain, 0.0, 1.0); // streaks of greyer water: no evenly bright patch
    float a = body * mix(0.78, 0.97, white) * mix(0.7, 1.0, supply);
    a = max(a, 0.4 * supply * smoothstep(th - 0.2, th, d) * (0.9 + detail)); // loose water at a stream's edge
    // a strong flow: clear water between the streams, dark, with the ground faintly through it
    float film = 0.8 * strong;
    // past the lip the river itself runs on over the edge (s0surface, fallstrands::kTrialApronM); the sheet's clear water
    // comes over it gradually and is whole before the river ends, for a thinner strong flow too: nothing under it there
    film = max(film, 0.93 * smoothstep(0.15, 0.8, q) * (1.0 - smoothstep(1.2, 2.5, fragUV.y)));
    // whole where the river's run over the lip ends, or its last edge shows through as a line
    film *= smoothstep(-0.15, 0.35, fragUV.y + 0.3 * (d - 0.5)) * step(-0.05, fragUV.y);
    // no streams run in the outer metre of a side, and the film alone stood there as one flat dark panel with a ruled
    // edge: below the lip it thins out raggedly towards the sides, with the moving pattern
    float zone = clamp(0.2 * width, 0.5, 2.2);
    float ragged = smoothstep(0.1, 1.0, side / zone + 1.4 * (d - 0.5) + 0.9 * (streak - 0.5));
    // and further in, it is uneven in thin upright threads, not one shade
    float thread = 1.0 - 0.6 * (1.0 - smoothstep(0.7 * zone, 1.7 * zone, side)) *
                             (1.0 - smoothstep(0.35, 0.65, streak + 0.6 * (d - 0.5)));
    film *= mix(1.0, ragged * thread, smoothstep(0.2, 1.5, fragUV.y));
    float clearA = film * (1.0 - a);
    white *= a / max(a + clearA, 1e-3); // the film's share of the pixel is not white
    a += clearA;
    // at the lip the white comes up slowly and the sheet is soft at the sides: a solid white lip showed the sheets' and
    // the lip columns' straight edges
    white *= mix(0.35, 1.0, smoothstep(-0.2, 1.2, fragUV.y));
    a *= mix(smoothstep(0.0, 0.6, side), 1.0, smoothstep(-0.2, 1.2, fragUV.y));
    // before the lip only the white lies on the river, which is drawn there
    a *= mix(smoothstep(-1.0, -0.1, fragUV.y) * white, 1.0, smoothstep(-0.05, 0.35, fragUV.y));
    return a * smoothstep(0.0, 0.08, side);
}

// (#6033) The trial's sheet, on a short path: light and fog come from the vertices, and gamma is 2 instead of 2.2, so
// that a pixel is little more than the pattern's three fetches.
void trialMain()
{
    float white, onset, d, streak, grain, back, shade;
    float alpha = trialSheet(white, onset, d, streak, grain, back, shade);
    // the foot: over its last metres (fragColor.g 1 .. 0) the streams break into dense churned white, gaps and all, which
    // hides what is behind; it does not fade out above the pool
    float side = min(fragColor.b, 1.0 - fragColor.b) * mod(floor(fragColor.a * 255.0 - 127.5), 32.0);
    float churn = smoothstep(0.15, 0.85, 1.0 - fragColor.g + 0.6 * (d - 0.5) + 0.35 * grain) * smoothstep(0.0, 0.5, side);
    white = mix(white, clamp(0.72 + 0.8 * (d - 0.5) + 0.7 * grain, 0.0, 1.0), churn);
    alpha = mix(alpha, max(alpha, 0.96), churn) * smoothstep(0.0, 0.06, fragColor.g);
    if (alpha < 0.004) discard; // a gap: no blend
    // looked down on, the lip is water, not a white band: from above the sheets' first metres, seen through and cut by
    // the lip columns' water, showed as hard-edged white panels. By the eye's height, not the sheet's normal: the
    // sheet's arc faces a camera in front of the lip too
    white *= 1.0 - trialLight.y * (1.0 - smoothstep(0.4, 4.5, onset));
    // clear water: the river's green at the lip, darker further down, rippled, with faint long glints
    vec3 clearCol = mix(vec3(0.24, 0.43, 0.44), vec3(0.12, 0.27, 0.28), smoothstep(0.4, 2.5, onset));
    clearCol = clearCol * (0.6 + 0.8 * d) + 0.45 * max(streak - 0.6, 0.0);
    clearCol *= 1.0 - 0.35 * shade;
    clearCol = mix(clearCol, vec3(0.40, 0.55, 0.60), 0.75 * back * smoothstep(0.2, 1.5, onset)); // the streams behind
    vec3 col = mix(mix(clearCol, vec3(0.55, 0.70, 0.78), white), vec3(0.93, 0.96, 0.98), white * white * (3.0 - 2.0 * white));
    float light = max(trialLight.x, mix(trialLight.x, daylight * 0.85, white)); // GUESS: aerated water scatters the sky's light
    col = min(col * col * (ambient + vec3(light * light)), vec3(1.44));
    finalColor = vec4(sqrt(mix(col, trialFog.rgb, trialFog.a)), alpha);
}

void main() {
    if (fallTrial != 0 && s0Sheet != 0 && fragColor.a > 0.5 && fragFlow.x >= 0.0) {
        trialMain();
        return;
    }
    vec3 n = normalize(fragNormal);
    vec3 v = normalize(viewPos - fragPosition);
    vec3 rel = fragPosition - bodyCentre;
    float s = length(rel) > 0.0 ? dot(normalize(rel), realSun) : 1.0;
    float t = clamp((s + 0.10) / 0.12, 0.0, 1.0);
    float day = t * t * (3.0 - 2.0 * t);
    float light = day * 0.45 + 0.55 * max(dot(n, sunDir), 0.0) + 0.25 * max(dot(-n, sunDir), 0.0); // thin water: lit through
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
