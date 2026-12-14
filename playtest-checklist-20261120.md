# Playtest checklist: build daad14a (m84-integration), with multiplayer (GNS)

Since your last build (604ab7f). The previous exe is kept as game.exe.604ab7f-backup.

## Worth looking at
- **Caves, all new (#1022, #1036, #1038):** graph tunnels on by default, natural cave mouths, jagged walls with solid rock behind them (no voids). Check: walking into a mouth; inside a tunnel; light at the mouth; a few thin dark slivers near a mouth are known. Swamps and floodplains keep their roofs (#988). Old saves get the new caves.
- **Water flow drawing (#981):** currents on dug channels and streams show real flow now (not planned flow).
- **Off hand (#977, #979, #980):** RMB places the off hand's block stack with a tool in hand; the lantern is a steady light in either hand; a bucket in the off hand scoops or pours where you aim.
- **Hotbar (#983):** items with no use are just held; the telescope opens by RMB or from the off hand.
- **Tier reached (#976):** banner, fanfare and sparkles.
- **Tree hover (#975):** names size and species.
- **Lighting (#986, #989, #1005):** AO 2x on parts and foliage; sunlit floor patches light rooms a little; the far forest is stronger and on.
- **Bug reports (#974):** an outbox that resends, a notice that stays, a count on the pause menu.
- **Multiplayer skills (#985, #990, #992):** the server counts XP (digging, felling, farming, eating, nights) and checks perk spends. Protocol 33: old clients can't join.

## Not in this build
- #1044 (server applies perks to digs and yields; team XP share): waiting on the runner.
- Water fixes for #968, #982 and #1041 (under-spill at dams): waiting for your decision.

## Known issues
- A dam's pool stands about 0.5 m over its crest (#1041): the sim under-spills; the old caves' leak hid it.
- Dug channels near a river settle slowly (#1032).
