#version 330

// Art models (#2454, src/engine/artdraw.cpp): .glb meshes in their model space, placed by matModel (the node's transform,
// the object's, then the body's localModel, relative to the render origin). Shared by the lit pass (art.fs) and the
// shadow cascades (art_depth.fs).
layout(location = 0) in vec3 vertexPosition;
layout(location = 1) in vec2 vertexTexCoord;   // glTF TEXCOORD_0, origin top-left (the textures are uploaded top row first)
layout(location = 2) in vec3 vertexNormal;

uniform mat4 matModel;
uniform mat4 matViewProj;

out vec3 fragPosition;  // render space
out vec3 fragNormal;
out vec2 fragUV;

void main()
{
    vec4 world = matModel * vec4(vertexPosition, 1.0);
    fragPosition = world.xyz;
    fragNormal = transpose(inverse(mat3(matModel))) * vertexNormal; // non-uniform scales
    fragUV = vertexTexCoord;
    gl_Position = matViewProj * world;
}
