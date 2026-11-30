#ifndef ART_TEST_GLB_H
#define ART_TEST_GLB_H

// Test .glb files the art scenarios write into their run folder (visual_art_model.cpp).
#include <string>

// A 1 m cube centred on the origin with a red-and-blue checker texture (8 x 8 pixels, squares `cell` pixels wide: 4 = a
// 2x2 checker). sampler: the glTF sampler object as JSON ("{}": the defaults, linear). Returns path.
std::string WriteCubeGlb(const std::string& path, const char* sampler = "{}", int cell = 4);

#endif
