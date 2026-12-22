// The part shapes' tile atlas (#2672 batch H), shared by parts.vs (each tile's mean) and parts.fs (the tiles).
// (#2672 batch H) The pixel tiles of the art models (#2550) for the shapes: 4 x 2 slots of 64 px, one tile a metre as on
// the models (resources/textures/parts_tiles.png, Z:\art-sources\tiles\atlas_build.py; plots.cpp binds it). Anything
// else in texture0 (raylib's 1 x 1 default: the file missing, or another draw with this shader) keeps every pattern
// procedural.
uniform sampler2D texture0;
bool partTiles() { return textureSize(texture0, 0) == ivec2(256, 128); }

const vec2 kTileSlot = vec2(0.25, 0.5);
vec2 tileOrigin(int slot) { return vec2(float(slot % 4), float(slot / 4)) * kTileSlot; }

// The atlas slot of a pattern (atlas_build.py SLOTS), -1 for the procedural ones: cut stone, metal plate, planks, brick,
// a log's bark (its sides; the ends keep their rings). ln: the face's normal in part space.
int tileSlot(int pat, vec3 ln)
{
    if (pat == 1) return 0;
    if (pat == 2) return 1;
    if (pat == 6) return 2;
    if (pat == 8) return 3;
    if (pat == 11 && abs(ln.y) < 0.5) return 4;
    return -1;
}
