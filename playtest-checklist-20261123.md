# Playtest 2026-11-23 afternoon - build 037326ab

Backup of the previous exe: game.exe.9e013cfb-backup. Mark everything on the board (grouped by category):
https://claude.ai/artifact/MBu4PbuNrgXXP5khnkWjt9

How to parry (asked last night): hold a shield in the off hand (Q slot); hold RMB to block. Raising the block right before a melee hit or bite lands parries it ("Parried! The X staggers"). The window depends on the shield: round/wooden 0.33 s, buckler 0.45 s, tower 0.22 s. With no shield there is no block or parry (making this discoverable in-game is #1713).

Highlights to try:
- Creatures: world_30 trimmed; big crowds cheap (AI tiers + threading); Lost Miners underground by day.
- Combat: weapons swing at nothing; the blade edge follows the swing; Settings > Subtitles (corner captions with arrows).
- Dungeons: built crypt/bunker rooms, a locked vault + dungeon_key, a secret room behind odd stone, a lever + portcullis, breakable urns.
- Building: single blocks on the aimed face, ladders stack, chests return exact stacks, hoe vs shovel, Catalog slot size.
- Factory: machine components (lathe, wiremill, assemblies); old cable lines over 32 EU/t brown out (expected).
- Water: no floating river slopes; no sheet in dry pits; buckets/pumps take the right amount.
- Settings: MSAA 2x default (your file says 4x), 'Balanced' detail, frame cap slider (Uncapped/1-240).
- Optional: set RAYLIBGAME_FAR_CHEAP=150 before launching to try the cheaper far-terrain shader.

Note: part ids on ladder builds shifted (the dungeon Lever), so built parts in old ladder saves (world_29/30/31) may show as the wrong part. Use a fresh world for building tests.
If digging near a river floods a hole: note the HUD lat/lon and world (or F10).
Profiling (optional): $env:RAYLIBGAME_PROFILE=1, then launch, then quit from the menu.
