# A precursor relay (#3822): a walled plate deck round a dead mast, two sentinels still on watch. 7 x 7 m.
# Only precursor ruin sites use the sets in this folder (never the surface pool). Numbers GUESS (playtest).
# Commands: see ../ruined_watchtower.st; "guard <species> <n> [radius m]": set down round the site when it is built.
name Precursor relay
kind ruin
biomes any
weight 1.0
bury 0.25
decay 0.25
walls block 0 0 0 13 3 13 stone_brick
clear 6 0 0 7 3 1
fill block 6 0 6 7 9 7 iron_plate
loot 3 0 9 ruin_rare
guard ruin_sentinel 2 12
