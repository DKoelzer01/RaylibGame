// (#4858) A tree's wind sway, worked out once per instance: xy the leaf flutter (per m of height, along t0/b0), zw the
// storm lean (per m of height squared). The vertex only bends by height. Shared by tree_cull.comp (the culled draws, view
// and shadow passes alike) and trees.vs (unculled draws). trees.cpp WindReach mirrors the sizes. Needs wind.glsl and `time`.
vec4 treeWind(vec3 root, vec3 up, vec3 t0, vec3 b0, float h, mat3 toRender)
{
    // Wind on leaves: a sway growing with height. With the wind field (#650) it grows with the local wind, and strong
    // wind (storms, bursts) leans the whole tree downwind, more toward the top, swaying with the gusts. No damage.
    vec2 flutter = vec2(sin(time * 0.9 + h * 30.0), sin(time * 0.7 + h * 17.0));
    if (windOn <= 0.5) return vec4(flutter * 0.04, 0.0, 0.0);
    vec4 w = windAt(root);
    vec3 wl = transpose(toRender) * w.xyz; // render -> body-local directions
    wl -= up * dot(wl, up);
    float speed = length(wl);
    vec3 wdir = speed > 1e-3 ? wl / speed : t0;
    // (#1083) Fixed sway rates (a rate growing with the speed sped the cycle up in wind and jerked the phase at every
    // gust); the wind sets only the size, capped so storms stay subtle.
    float amp = min(0.02 + 0.004 * speed, 0.06);
    float lean = 0.05 * clamp((speed - 8.0) / 12.0, 0.0, 1.2) * (1.0 + 0.35 * sin(time * 1.2 + h * 9.0));
    return vec4(flutter * amp, vec2(dot(wdir, t0), dot(wdir, b0)) * lean);
}
