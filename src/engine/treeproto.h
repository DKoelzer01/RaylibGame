#pragma once
#include <vector>

struct TreeProtoMesh {
    std::vector<float> pos, nrm;      // float triples per vertex
    std::vector<unsigned char> col;   // 4 bytes per vertex: r leaf/bark, g shade, b card, a
    float trunkRadius = 0.0f, trunkHeight = 0.0f;
};

void ProtoNear(TreeProtoMesh& m, unsigned int seed, bool conifer);
void ProtoMid(TreeProtoMesh& m, unsigned int seed, bool conifer);
