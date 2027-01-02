#version 330
// Waterfall sheets and their foam (#540, src/space/waterfalls.cpp): vertices come in render space.
in vec3 vertexPosition;
in vec3 vertexNormal;
in vec2 vertexTexCoord;   // sheet: (across 0..1, metres fallen); foam disc: (0..1, 0..1) round its centre
in vec2 vertexFlow;       // (#6033) trial sheets only: the lip column's depth (m) and speed (m/s); else unset
in vec4 vertexColor;      // r: the fraction fallen (sheet); g: opacity (far fade); b: animation (0 = static); a: 1 sheet, 0 foam disc

uniform mat4 mvp;
// (#6033) the trial's sheets: what varies slowly is worked out per vertex (their quads are at most a column), so that a
// pixel of them costs little
uniform int fallTrial;
uniform vec3 fallUp;
uniform vec3 sunDir;
uniform vec3 realSun; // towards the real sun (not the moon's light in sunDir)
uniform vec3 bodyCentre; // the drawn body's render-space centre
uniform vec3 viewPos;
uniform vec4 fogShell;
uniform float fogDensity;
uniform vec3 fogColor;

#include "skyphys_haze.glsl"

out vec3 fragPosition;
out vec3 fragNormal;
out vec2 fragUV;
out vec4 fragColor;
out vec2 fragFlow;
out vec4 trialFog;    // rgb the fog's colour, a its share
out vec4 trialLight;  // x the sun's light, y how far the eye looks down on the point (0 .. 1), z how near the eye is
out float daylight; // (#6966) 1 by day, 0 with the real sun below the horizon: gates the light floors only
                      // (1 up to 18 m, 0 from 35 m: the close-up detail), w where the streams behind show, m across

void main() {
    fragPosition = vertexPosition;
    fragNormal = vertexNormal;
    fragUV = vertexTexCoord;
    fragColor = vertexColor;
    fragFlow = vertexFlow;
    trialFog = vec4(0.0);
    trialLight = vec4(0.0);
    daylight = 1.0;
    if (fallTrial != 0) {
        vec3 rel = vertexPosition - bodyCentre;
        float s = length(rel) > 0.0 ? dot(normalize(rel), realSun) : 1.0;
        float t = clamp((s + 0.10) / 0.12, 0.0, 1.0);
        daylight = t * t * (3.0 - 2.0 * t);
        vec3 n = normalize(vertexNormal);
        float dist = length(viewPos - vertexPosition), fogDist = dist;
        vec3 rd = (vertexPosition - viewPos) / max(dist, 1e-3);
        if (fogShell.w > 0.0) {
            vec3 oc = viewPos - fogShell.xyz;
            float b = dot(oc, rd), cc = dot(oc, oc) - fogShell.w * fogShell.w, disc = b * b - cc;
            float t0 = disc > 0.0 ? -b - sqrt(disc) : 0.0, t1 = disc > 0.0 ? -b + sqrt(disc) : 0.0;
            fogDist = max(0.0, min(t1, fogDist) - max(t0, 0.0));
        }
        trialFog = vec4(SkyPhysFog(vertexPosition, viewPos, fogColor), clamp(1.0 - exp(-fogDist * fogDensity), 0.0, 1.0));
        // a second layer of streams kBackM behind the sheet, seen along the view ray; n is level on the hanging part
        const float kBackM = 0.45;
        float shift = dot(rd, cross(fallUp, n)) * sign(vertexFlow.y) * kBackM / max(abs(dot(rd, n)), 0.35);
        trialLight = vec4(daylight * 0.45 + 0.55 * max(dot(n, sunDir), 0.0) + 0.25 * max(dot(-n, sunDir), 0.0),
                          smoothstep(0.45, 0.75, dot(fallUp, -rd)), 1.0 - smoothstep(18.0, 35.0, dist), shift);
    }
    gl_Position = mvp * vec4(vertexPosition, 1.0);
}
