# Write a unit test: a creature keeps chasing its target out to its chase range

In `src/space/creatures.cpp`, `Brain_Step` takes a hostile player as a target when it is within the creature's aggro
range (`range=`) and seen or heard, and keeps chasing that same target out to its chase range (`chase=`); past the chase
range it gives up, and does not take the player again from beyond the aggro range. (It used to drop the target as soon
as it stepped past the aggro range.)

**Write the GoogleTest `TEST(Creatures, ChaseKeptToChaseRange)`** in the existing `#ifdef RAYLIBGAME_UNIT_TESTS`
block at the end of the file. The block already has helpers: `Player(float dist)` (a seen player percept),
`Step(BrainState&, const CreatureSpec&, double now, std::vector<Percept>)` returning the brain's output (`.mood`), and
other tests show how to parse a spec with `Creatures_ParseLine("name | beast | aggro=... range=12 chase=30 sight=1000
darksight=1 damage=8 reach=1.8", c, &err)` and set `c.factionIdx = Factions().find(c.faction)` (skip with
`GTEST_SKIP()` when `Faction_Player() < 0` or the beast faction is missing, as they do). For both `aggro=predator` and
`aggro=territorial`, with range 12 and chase 30, one `BrainState` stepping in time: not taken at 13 m; taken at 11 m
(`Mood::Chase`); still chased at 13 m and 29 m; given up at 31 m; not taken again at 20 m. Don't change any code
outside the test.
