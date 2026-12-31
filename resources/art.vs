#version 430

// Art models (#2454, src/engine/artdraw.cpp): .glb meshes in their model space, placed by the instance's model matrix (the node's
// transform, the object's, then the body's localModel, relative to the render origin). Skinned meshes (jointBase >= 0) first blend
// up to four joint matrices from the frame's Joints buffer (model space: art::JointMatrices). Shared by the lit pass
// (art.fs) and the shadow cascades (art_depth.fs). GLSL 4.30 for the storage buffer (GL 4.3 is the game's minimum).
layout(location = 0) in vec3 vertexPosition;
layout(location = 1) in vec2 vertexTexCoord;   // glTF TEXCOORD_0, origin top-left (the textures are uploaded top row first)
layout(location = 2) in vec3 vertexNormal;
layout(location = 6) in uvec4 vertexJoints;    // indices into the skin's joints
layout(location = 7) in vec4 vertexWeights;    // unorm8, sum 1

// row_major: raylib's Matrix struct stores m0, m4, m8, m12 first (row by row); uploaded as it is.
layout(std430, binding = 20, row_major) readonly buffer Joints { mat4 joints[]; };

// (#4846) Per instance of one draw: jointBase is the skin's first matrix in joints[] (< 0: not skinned).
struct Instance { mat4 model; int jointBase; float sunShut; int pad0, pad1; };
layout(std430, binding = 25, row_major) readonly buffer Instances { Instance instances[]; };

uniform mat4 matViewProj;
uniform int instBase;    // the draw's first entry in instances[]

out vec3 fragPosition;  // render space
out vec3 fragNormal;
out vec2 fragUV;
flat out float sunShut; // (#4881) how roofed or buried this instance is

void main()
{
    int i = instBase + gl_InstanceID;
    mat4 m = instances[i].model;
    int jointBase = instances[i].jointBase;
    sunShut = instances[i].sunShut;
    if (jointBase >= 0) {
        ivec4 j = ivec4(vertexJoints) + jointBase;
        m = m * (vertexWeights.x * joints[j.x] + vertexWeights.y * joints[j.y]
                      + vertexWeights.z * joints[j.z] + vertexWeights.w * joints[j.w]);
    }
    vec4 world = m * vec4(vertexPosition, 1.0);
    fragPosition = world.xyz;
    fragNormal = transpose(inverse(mat3(m))) * vertexNormal; // non-uniform scales
    fragUV = vertexTexCoord;
    gl_Position = matViewProj * world;
}
