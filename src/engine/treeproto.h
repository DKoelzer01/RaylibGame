#pragma once
#include <vector>

struct TreeProtoMesh {
    std::vector<float> pos, nrm;      // float triples per vertex
    std::vector<unsigned char> col;   // 4 bytes per vertex: r leaf/bark, g shade, b card, a
    float trunkRadius = 0.0f, trunkHeight = 0.0f;
};

// The size to scale a mesh to (m at scale 1): top above the base, horizontal reach from the axis, and the trunk's half width at
// its foot. 0: the prototype's own.
struct TreeProtoFit { float height = 0.0f, reach = 0.0f, trunkRadius = 0.0f; };

void ProtoNear(TreeProtoMesh& m, unsigned int seed, bool conifer, const TreeProtoFit& fit = {});
void ProtoMid(TreeProtoMesh& m, unsigned int seed, bool conifer, const TreeProtoFit& fit = {});
void ProtoFar(TreeProtoMesh& m, unsigned int seed, bool conifer, const TreeProtoFit& fit = {});
