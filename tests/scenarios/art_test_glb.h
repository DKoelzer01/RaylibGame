#ifndef ART_TEST_GLB_H
#define ART_TEST_GLB_H

// Test .glb files the art scenarios write into their run folder (visual_art_model.cpp).
#include <string>

// A 1 m cube centred on the origin with a 2x2 red-and-blue checker texture (8 x 8 pixels). Returns path.
std::string WriteCubeGlb(const std::string& path);

#endif
