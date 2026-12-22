#version 330

// Build plot sections (plots.h): merged part meshes with flat normals and per-face vertex colours
// (alpha = the surface pattern id, see parts.fs). Positions are section-local plot space, so the
// patterns stay fixed to the 0.5 m build grid.
in vec3 vertexPosition;
in vec3 vertexNormal;
in vec4 vertexColor;
in vec2 vertexTexCoord;   // x: 1 - the face's sky light (ambient; plots.cpp; #216, #922); y: how buried the cell is (sun). Without: 0 = open

uniform mat4 mvp;
uniform mat4 matModel;

#include "parts_tiles.glsl" // texture0, partTiles(), tileSlot()

out vec3 fragPosition;
out vec3 fragNormal;
out vec4 fragColor;
out vec3 fragLocal;
out vec3 fragLocalNormal;
out float fragSky;        // 1 open to the sky .. 0 enclosed or buried (scales the ambient)
out float fragSun;        // 1 .. 0 buried ~10 m+ (scales the sun: a roof's own shadow comes from the shadow map, #922)
// (#4857) Per-face constants (a face's vertices share colour and pattern), so worked out here, not per fragment.
flat out vec3 fragBase;     // the vertex colour, sRGB -> linear
flat out vec3 fragTileMean; // the pattern's atlas tile's mean, linear: one texel of mip 6 (4 x 2 in all); parts.fs tile()

void main()
{
    fragSky = 1.0 - clamp(vertexTexCoord.x, 0.0, 1.0);
    fragSun = 1.0 - clamp(vertexTexCoord.y, 0.0, 1.0);
    fragPosition = vec3(matModel * vec4(vertexPosition, 1.0));
    fragNormal = normalize(mat3(matModel) * vertexNormal);
    fragColor = vertexColor;
    fragBase = pow(vertexColor.rgb, vec3(2.2));
    int pat = int(vertexColor.a * 255.0 + 0.5);
    if (pat == 17) pat = 6; // a ladder's wood is the planks'
    int slot = tileSlot(pat, vec3(0.0)); // the log's side slot for any face: parts.fs never samples it on the ends
    fragTileMean = vec3(1.0);
    if (slot >= 0 && partTiles()) fragTileMean = pow(textureLod(texture0, tileOrigin(slot) + 0.5 * kTileSlot, 6.0).rgb, vec3(2.2));
    fragLocal = vertexPosition;
    fragLocalNormal = vertexNormal;
    gl_Position = mvp * vec4(vertexPosition, 1.0);
}
