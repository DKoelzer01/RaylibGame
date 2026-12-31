#pragma once
// --crack-check (#725): holes in the terrain show the magenta clear colour. CrackHoles counts the magenta samples enclosed
// by drawn pixels (holes), not those connected to the top edge (open sky; skyOut, when given). step: every step-th pixel.
// rayToSky (#904/#910): an enclosed patch whose middle pixel's ray from the camera misses the ground is sky too (gaps
// between tree canopies).
#include <functional>
#include <raylib.h>
#include <string>
long CrackHoles(const Color* px, int w, int h, int step, long* skyOut, const std::function<bool(int, int)>& rayToSky = {});

// (#5165) The picture is one flat colour: all but 1 pixel in 1000 (or fewer) within 4 levels of the first one (RGB). A 3D
// view that was not drawn reads back like this; so does no picture at all (n = 0).
bool FlatPicture(const Color* px, long n);

// (#6710) Where the flat-view evidence PNG goes: inside the scenario run folder when there is one
// (CI uploads that folder), else beside bench.png in the working directory.
std::string FlatEvidencePath(const std::string& runDir);
