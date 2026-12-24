# A natural rift: a crystal arch (#3804). Two quartz posts, a quartz lintel across their tops,
# an amethyst heart between them. Placed as a pair by RiftPairFor; PickSet never picks it.
# It is built fallen (BuildSite, #3859): only the posts' two lowest cells (the stumps: they cannot be broken); players
# place the rest, the keystone (the lintel's middle cell) last.
# GUESS (#3859): which parts are fallen.
name Rift arch
kind rift
biomes any
fill post 0 0 0 0 3 0 quartz_block
fill post 2 0 0 2 3 0 quartz_block
fill cube 0 4 0 2 4 0 quartz_block
keystone 1 4 0
fill cube 1 0 0 1 1 0 amethyst_block
