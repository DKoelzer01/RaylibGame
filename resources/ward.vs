#version 330
// Ward domes (#2776, src/space/wardfx.cpp): a unit sphere scaled to the dome, under the ward's own model matrix.
in vec3 vertexPosition;
in vec3 vertexNormal;

uniform mat4 mvp;
uniform mat4 matModel;

out vec3 fragWorld;   // render space
out vec3 fragNormal;  // render space
out vec3 fragDir;     // the unit direction from the dome's centre, in the ward's own axes (hits and up are given in them)

void main() {
    fragWorld = (matModel * vec4(vertexPosition, 1.0)).xyz;
    fragNormal = normalize(mat3(matModel) * vertexNormal);
    fragDir = normalize(vertexPosition);
    gl_Position = mvp * vec4(vertexPosition, 1.0);
}
