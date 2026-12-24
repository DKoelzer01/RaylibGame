# The ancient ruin gate (#3861, placement only): a broken, dormant gate. One on Terra, placed from the seed by
# GateSite (structures.cpp); PickSet never picks it, and repair/travel (rift ends only) never touch it.
# GUESS: the look. A dais, one whole pillar, one snapped, half a lintel, fallen pieces; no heart crystal.
# The stone_brick takes the biome's stone; the obsidian stays. It faces along z.
name Dormant ancient gate
kind gate
biomes Desert Badlands Tundra Alpine Polar
fill cube 0 0 0 12 0 4 stone_brick
fill cube 1 1 1 2 10 3 obsidian_block
fill cube 1 11 1 6 12 3 obsidian_block
part cube 7 12 2 0 obsidian_block
fill cube 10 1 1 11 4 3 obsidian_block
part cube 10 5 1 0 obsidian_block
part cube 10 5 2 0 obsidian_block
part cube 10 6 2 0 obsidian_block
fill cube 6 1 3 8 2 4 obsidian_block
part cube 9 1 4 0 obsidian_block
part cube 8 1 0 0 stone_brick
part cube 9 1 0 0 stone_brick
part cube 9 1 1 0 stone_brick
part cube 5 1 0 0 stone_brick
