#version 330

// Particles (#2087): the day light the CPU gives (sun angle x sky, display-encoded as before, so daylight looks unchanged)
// plus the local lights every world shader gets through lampLight(): the headlamp, a held torch, the point lights and the
// light grid (torches, lamps, flares). A puff has no surface, so it is lit as if it faced the eye.
in vec3 fragPosition;
in vec2 fragTexCoord;
in vec4 fragColor;
in float fragDay;
in float fragSoft;

uniform sampler2D texture0;
uniform sampler2D sceneDepth; // (#4860) the opaque scene's depth so far (reverse-Z: depth = near / view distance)
uniform int softOn;           // 0: no depth copy, puffs stay hard
uniform vec3 viewPos;
uniform vec3 fogColor;      // linear
uniform float fogDensity;   // unset (0): no fog
uniform vec4 fogShell;      // atmosphere: centre + outer radius (w = 0: fog the whole distance)

#include "shadow.glsl"
#include "skyphys_haze.glsl" // (#4844) the fog colour of the terrain

out vec4 finalColor;

void main()
{
    vec4 sprite = texture(texture0, fragTexCoord);
    vec3 n = normalize(viewPos - fragPosition);
    vec3 albedo = pow(fragColor.rgb, vec3(2.2));
    vec3 color = albedo * (vec3(pow(fragDay, 2.2)) + lampLight(fragPosition, n));
    vec3 shown = pow(max(color, vec3(0.0)), vec3(1.0 / 2.2)) * sprite.rgb;
    // (#4844) The terrain's distance fog, over the part of the view ray inside the air. Mixed in linear, after the sprite,
    // so a puff fogged out has the fog's colour over its whole quad.
    float dist = length(viewPos - fragPosition);
    float fogDist = dist;
    if (fogShell.w > 0.0) {
        vec3 rd = (fragPosition - viewPos) / max(dist, 1e-3);
        vec3 oc = viewPos - fogShell.xyz;
        float b = dot(oc, rd), cc = dot(oc, oc) - fogShell.w * fogShell.w, disc = b * b - cc;
        float t0 = disc > 0.0 ? -b - sqrt(disc) : 0.0, t1 = disc > 0.0 ? -b + sqrt(disc) : 0.0;
        fogDist = max(0.0, min(t1, fogDist) - max(t0, 0.0));
    }
    float fog = clamp(1.0 - exp(-fogDensity * fogDist), 0.0, 1.0);
    if (fog > 0.0) shown = pow(mix(pow(shown, vec3(2.2)), SkyPhysFog(fragPosition, viewPos, fogColor), fog), vec3(1.0 / 2.2));
    float alpha = fragColor.a * sprite.a;
    if (softOn == 1 && fragSoft > 0.5) {
        // (#4860) Fade over the last 0.35 m (view distance) in front of the scene. Nothing drawn there (depth 0): whole.
        float dS = texelFetch(sceneDepth, ivec2(gl_FragCoord.xy), 0).r;
        if (dS > 0.0) alpha *= clamp((gl_FragCoord.z / dS - 1.0) / gl_FragCoord.w / 0.35, 0.0, 1.0);
    }
    finalColor = vec4(shown, alpha);
}
