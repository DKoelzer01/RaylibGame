#version 330
// Waterfall sheets and their foam (#540, src/space/waterfalls.cpp): vertices come in render space.
in vec3 vertexPosition;
in vec3 vertexNormal;
in vec2 vertexTexCoord;   // sheet: (across 0..1, metres fallen); foam disc: (0..1, 0..1) round its centre
in vec2 vertexFlow;       // (#6033) trial sheets only: the lip column's depth (m) and speed (m/s); else unset
in vec4 vertexColor;      // r: the fraction fallen (sheet); g: opacity (far fade); b: animation (0 = static); a: 1 sheet, 0 foam disc

uniform mat4 mvp;

out vec3 fragPosition;
out vec3 fragNormal;
out vec2 fragUV;
out vec4 fragColor;
out vec2 fragFlow;

void main() {
    fragPosition = vertexPosition;
    fragNormal = vertexNormal;
    fragUV = vertexTexCoord;
    fragColor = vertexColor;
    fragFlow = vertexFlow;
    gl_Position = mvp * vec4(vertexPosition, 1.0);
}
