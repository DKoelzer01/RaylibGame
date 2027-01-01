#version 330

// Art models (#2454): glTF metallic-roughness materials lit as the instance batch (instanced.fs) lights machines and
// animals: the sun with shadows (shadow.glsl), the night side, sky ambient (hemisphere.glsl), the headlamp and local
// lights, a specular from the roughness, emissive glow, and the haze. Writes display-encoded colour like every world shader.
in vec3 fragPosition;
in vec3 fragNormal;
in vec2 fragUV;

uniform vec3 viewPos;
uniform vec3 sunDir;
uniform vec3 ambient;
uniform vec3 fogColor;
uniform float fogDensity;
uniform vec4 fogShell;
uniform vec4 sunOccluder;   // the nearest planet blocks the sun (night side)

uniform vec4 baseColor;     // linear factor (glTF)
uniform vec3 emissive;      // linear, times KHR_materials_emissive_strength
uniform vec2 metalRough;    // factors
uniform vec4 maps;          // which textures are bound: base colour, normal, metal-rough, emissive
uniform float alphaCutoff;  // < 0: opaque
uniform float flatLight;    // >= 0: the viewmodel (ArtDraw_DrawNow, #2511): display colour x this, no sun, shadows or fog
uniform sampler2D texBase;
uniform sampler2D texNormal;
uniform sampler2D texMetalRough;
uniform sampler2D texEmissive;

flat in float sunShut; // (#4881) Minimal: how roofed or buried this instance is
#include "shadow.glsl"
#include "hemisphere.glsl"

out vec4 finalColor;

// The normal map's tangent frame from the screen derivatives of position and UV (no tangents in the vertex data).
vec3 perturb(vec3 n, vec3 p, vec2 uv, vec3 tn)
{
    vec3 dp1 = dFdx(p), dp2 = dFdy(p);
    vec2 du1 = dFdx(uv), du2 = dFdy(uv);
    vec3 dp2perp = cross(dp2, n), dp1perp = cross(n, dp1);
    vec3 T = dp2perp * du1.x + dp1perp * du2.x;
    vec3 B = dp2perp * du1.y + dp1perp * du2.y;
    float invmax = inversesqrt(max(max(dot(T, T), dot(B, B)), 1e-12));
    // glTF's +Y (green) points toward -v (the UV origin is top-left): B runs along +v, so green is flipped.
    return normalize(mat3(T * invmax, -B * invmax, n) * tn);
}

void main()
{
    vec4 base = baseColor;
    if (maps.x > 0.5) {
        vec4 t = texture(texBase, fragUV);
        base *= vec4(pow(t.rgb, vec3(2.2)), t.a); // sRGB texture -> linear
    }
    if (alphaCutoff >= 0.0 && base.a < alphaCutoff) discard;
    vec3 albedo = base.rgb;
    float metal = metalRough.x, rough = metalRough.y;
    if (maps.z > 0.5) { vec4 mr = texture(texMetalRough, fragUV); rough *= mr.g; metal *= mr.b; }
    vec3 glow = emissive;
    if (maps.w > 0.5) glow *= pow(texture(texEmissive, fragUV).rgb, vec3(2.2));
    vec3 n = normalize(fragNormal);
    if (!gl_FrontFacing) n = -n; // double-sided materials: the back face's own normal
    if (maps.y > 0.5) n = perturb(n, fragPosition, fragUV, texture(texNormal, fragUV).rgb * 2.0 - 1.0);
    if (flatLight >= 0.0) {
        // The viewmodel boxes' rule (viewmodel.cpp Box): display colour x light x (0.55 + 0.45 n.L), L fixed in view space.
        // Linear albedo x k^2.2 encodes to display albedo x k.
        float k = flatLight * (0.55 + 0.45 * max(dot(n, normalize(vec3(-0.45, 0.8, 0.4))), 0.0));
        finalColor = vec4(pow(max(albedo * pow(k, 2.2) + glow, vec3(0.0)), vec3(1.0 / 2.2)), 1.0);
        return;
    }

    float sunVis = 1.0;
    if (sunOccluder.w > 0.0) {
        vec3 oc = fragPosition - sunOccluder.xyz;
        float b = dot(oc, sunDir), c = dot(oc, oc) - sunOccluder.w * sunOccluder.w;
        if (b < 0.0) sunVis *= smoothstep(sunOccluder.w - max(sunOccluder.w * 0.04, -b * 0.03), sunOccluder.w + max(sunOccluder.w * 0.04, -b * 0.03), sqrt(max(c + sunOccluder.w * sunOccluder.w - b * b, 0.0)));
    }
    float ndl = max(dot(n, sunDir), 0.0);
    float sun = ndl > 0.0 ? sunVis * ndl * sunShadowNormal(fragPosition, n, sunDir, 1) * sunGate(1.0 - sunShut, 0.35, 0.55) : 0.0;
    vec3 v = normalize(viewPos - fragPosition);
    // A Blinn-Phong stand-in for metal-rough: smooth surfaces get a tight, bright highlight; metals tint it and lose
    // their diffuse.
    float power = mix(96.0, 6.0, rough);
    vec3 specColor = mix(vec3(0.04), albedo, metal) * mix(1.0, 0.15, rough);
    vec3 spec = specColor * pow(max(dot(n, normalize(sunDir + v)), 0.0), power) * (power + 8.0) / 8.0 * sun;
    vec3 diffuse = albedo * (1.0 - metal);
    vec3 amb = hemiOn() ? hemiAmbient(ambient, n) * 1.4 : ambient * (1.4 + 0.3 * n.y);
    vec3 color = diffuse * (amb + vec3(1.0, 0.96, 0.88) * sunTint() * sun + lampLight(fragPosition, n))
               + albedo * metal * amb * 0.5 + spec * sunTint();
    color += glow;

    float dist = length(viewPos - fragPosition), fogDist = dist;
    if (fogShell.w > 0.0) {
        vec3 rd = (fragPosition - viewPos) / max(dist, 1e-3);
        vec3 oc = viewPos - fogShell.xyz;
        float b = dot(oc, rd), cc = dot(oc, oc) - fogShell.w * fogShell.w, disc = b * b - cc;
        float t0 = disc > 0.0 ? -b - sqrt(disc) : 0.0, t1 = disc > 0.0 ? -b + sqrt(disc) : 0.0;
        fogDist = max(0.0, min(t1, fogDist) - max(t0, 0.0));
    }
    color = mix(color, fogColor, clamp(1.0 - exp(-fogDensity * fogDist), 0.0, 1.0));
    finalColor = vec4(pow(max(color, vec3(0.0)), vec3(1.0 / 2.2)), 1.0);
}
