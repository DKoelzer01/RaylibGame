---
id: ui-ux.subsystem-remote-action-sounds
title: "Other players' dig, place and chop sounds are played from replicated state, with no sound message"
kind: subsystem
area: ui-ux
topics: [multiplayer, audio]
sources: ["src/space/remoteactions.cpp:RemoteActionSounds_Update", "src/space/netclient.cpp:EditCueOf", "src/space/netclient.cpp:OnMessage", "src/space/animals.cpp:SwingCueIsClientPredicted", "#3916"]
paths: [src/space/remoteactions.cpp, src/space/netclient.cpp, src/space/main.cpp, src/space/animals.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 f2a87f10 coordinator-22
status: draft
---
There is no sound message on the wire (#3916). A client makes the cues itself.

**Swing cues.** `RemoteActionSounds_Update` runs in the frame loop (only when `!gHeadless`) over the avatars. It reads the
replicated `action` (1 dig or mine, 2 chop, 3 place or use) and `actionPhase`, and plays one cue per swing when the phase
crosses 0.5. Limits: one cue per session per 0.2 s, nothing beyond 48 m from the listener. Tests redirect it with
`RemoteActionSounds_SetCueSink`; suite `RemoteActionSounds`.

**Plot-edit cues.** `netclient.cpp` plays Build or Dig at the cell's centre when it applies `MsgPlotEdit` place, form or
remove (`EditCueOf`, 48 m). Silent: the actor's own session, session 0, new plots, micro edits, belt add and remove (no
single cell), and edits within 1 s of the join sync finishing.

**Terrain edits** (`MsgTerrainEdit`) apply silently: the swing cue is the only sound of a remote dig.

**Attacks on animals:** the attacker's client plays its own swing cue (`SwingCueIsClientPredicted`, test `AnimalsSwingCue`).

Frame-loop limits on testing sound: `ui-ux.gotcha-sound-updates-frame-loop`.
