# Playtest checklist: build (m84-integration tip), with multiplayer (GNS)

Since your last build (59c5517, this afternoon). The previous exe is kept as game.exe.59c5517-backup.

## Your playtest findings, fixed
- **Inventory preview** turns the way you drag (#1073).
- **Chat** no longer fires hotkeys (typing /gm won't open the map) (#1081).
- **Quest tree** window opens in front (#1077); **drag to pan, scroll to zoom** (#1078).
- **Tab window**: 70% opaque background (#1079); opens centred at ~70%, **drag to move, resize from the corner**, remembers its place (#1080). Please try moving/resizing and the quest tree pan/zoom: not testable by script.
- **Torches never burn out** (#1093). **Chopping progress** doesn't jump when switching tools (#1094).
- **Shore water** at digs: the generated sea stays flat next to digs (#1095). The flooded dug cells may still show facets (#1091, in progress).
- **Camera jitter** standing on the ground: much steadier (#1072).
- **Grass is a state of dirt** (#1085): digging exposes bare dirt; **tilling** is a free brush that paints farmland with the furrow look; old farmland blocks converted. Look at the furrows.
- **Place/mine exploit** closed (#1097): placing then digging back gives slightly less than it cost.
- **Host list** shows only real worlds (no client_player) (#1110).
- **F10 recording** shows a REC indicator (#1119).
- **Menu host is admin** (#1086); **new players spawn without a jetpack** (#1087); felling near spawn: refusals logged, unknown plants dropped (#1107 part 1).
- **Wind**: stronger wind bends grass/trees more, not faster (#1083).
- **Dig preview**: a tinted disc and outline where the sphere cuts the ground (#1089).
- **Nights** a little darker (moonlight 0.12 -> 0.09) (#1117).
- **Shadow flicker while flying** (#1120) and **settled rivers keep their current** (#1121): NOT visually verified yet - please look. Revert switches exist if they look wrong.

## New
- **Lava tubes** (#1063): on volcano flanks, a sinuous tube under the slope with skylights and an exit.
- **Shaft lighting** (#1067): shafts and skylights lit from above (if #1137 made the build; see below).
- **Ghost blueprints** (#1074): parts you can't pay for stay as see-through ghosts and build themselves within 8 m.
- **Crash on quit** fix (#1133): tell me if a crash dialog appears when quitting.

## Not in this build
- Crafting from chests (#1104), multiplayer hit detection (#1108): waiting on their multiplayer checks.
- Chamber floating rock (#1116), cave entrances (#1115), placement rules/bricks (#1098), lunacrete removal (#1090), campfire toggle (#1103), partial stacks (#1102), temperature flicker (#1099), tree yield (#1100), slideshow (#1070/#1071), LOD holes (#910).

## Please check
- The F3 terrain-detail readout while flying fast (#1122: is the detail dropping above 15 m/s?) - if F3 shows it in this build.
- The tier-reached banner in single player (#226).
