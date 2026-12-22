// The wind field (#650, src/engine/wind.*): the gust texture (512 m tile: rolling waves, burst cells, direction swing)
// in the plane at an anchor near the player, sampled where the air now at p was when the pattern started (minus the
// drift), so gust fronts roll downwind. Same formula as Wind_At on the CPU. windOn 0: no wind (RAYLIBGAME_WIND=0).
uniform sampler2D windTex;
uniform float windOn;
uniform vec3 windOrigin;  // render space
uniform vec3 windE1;      // render-space tangent axes over the body's scale (dot gives body metres)
uniform vec3 windE2;
uniform vec2 windMeanU;   // (#4858) unit mean wind along e1/e2 (0 when the mean is nil), precomputed per frame
uniform vec3 windAxis1;   // (#4858) windE1 * |mean|, windE2 * |mean|: the swing scale folded in once per frame
uniform vec3 windAxis2;
uniform vec2 windShift;   // metres the air has moved along e1/e2 (wrapped to the period)
uniform float windStorm;  // 0 calm .. 1 storm
uniform float windPeriod; // the texture's span (m)
uniform float windOld;    // (#888 A/B) 1: the pre-#888 swings (RAYLIBGAME_WIND_888=0)

// xyz: the wind at p (render space, m/s), w: how much of a burst is passing (0..1).
vec4 windAt(vec3 p)
{
    if (windOn < 0.5) return vec4(0.0);
    vec3 r = p - windOrigin;
    vec2 uv = (vec2(dot(r, windE1), dot(r, windE2)) - windShift) / windPeriod;
    vec3 s = textureLod(windTex, uv, 0.0).rgb;
    float waves = s.r * 2.0 - 1.0;
    float thr = 0.80 - 0.14 * windStorm;
    float burst = smoothstep(thr, thr + 0.1, s.g);
    float factor = windOld > 0.5 ? max(0.15, 1.0 + 0.8 * waves + 1.0 * burst) : max(0.15, 1.0 + 0.5 * waves + 0.8 * burst); // (#888, as wind.cpp)
    float swing = 0.35 * (s.b * 2.0 - 1.0);
    vec2 dr = vec2(windMeanU.x * cos(swing) - windMeanU.y * sin(swing), windMeanU.x * sin(swing) + windMeanU.y * cos(swing));
    vec3 dir = windAxis1 * dr.x + windAxis2 * dr.y;
    return vec4(dir * factor, burst);
}
