# Playtest 2026-11-22: ladder + m84 (build 70b908b4)
Backup of your previous game.exe: game.exe.bfbec4cf-backup. Full list with notes: the playtest board.

## Ladder (progression)
- [ ] New game: tiers 0-3 tasks, the anvil, research at labs (tier 3 milestone checklist on the Research tab)
- [ ] Basic circuits by hand at tier 4; the LV assembler as an alternative (recipe picker "Makes")
- [ ] Tiered machines: an MV machine is orange, runs LV recipes overclocked (x2 speed, x3 EU/t); compressor and cutter
- [ ] Disassembly: an assembler set to Disassemble; worn items give back less

## Tools and weapons (customizable)
- [ ] Tools crafted from heads + handle + binding; names like "Bronze pickaxe"; tooltip lists the parts; wear bar per copy
- [ ] Old saves: your old tools convert (wear kept)
- [ ] Weapons: knife, sword, greatsword, spear, mace; heavy heads swing slower (numbers are first guesses)
- [ ] Gems: drop a gem onto a weapon to set it; ruby burns, sapphire chills, amethyst shocks; anvil repairs and takes a gem out (25% breaks)

## World and visuals
- [ ] Rivers fill their valleys (~28 m wide); heads show a trickle; no dry sand channels; New World "Water cycle" slider
- [ ] Nights darker; Settings > Graphics > Brightness; Settings > Gameplay > Colour vision
- [ ] Ores have patterns (bauxite nodules, coal seams, ilmenite crystals...)
- [ ] Main menu slideshow (24 new shots)
- [ ] Multiplayer if you host: hits on fleeing animals land; gems/status effects on other players' hits

## If something goes wrong
Crashes now write the cause to log.txt (and a dump in saves/logs). Tell me what you were doing.

## Added in the refreshed build (5d0137f3)
- [ ] /locate <feature> [n] and /tp <feature|lat lon>: cave, hillside, sinkhole, resurgence, chamber, karst, tube, volcano,
      ruin, dungeon, camp, wreck, wonder, spring, lake, river, biome:<name>, ore, ore:<kind>  (creative; /help lists them)
      If they say "No world here", that's #1555.
- [ ] Large caverns (50-150 m across, deep): try /locate chamber, or explore deep caves
