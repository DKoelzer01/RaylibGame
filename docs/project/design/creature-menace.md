# Cave menace director (#3690)

Ruling (user, 2026-12-11): caves get a menace director with a cap. Noise raises menace, creatures warn before attacking,
and at the cap they retreat home. Every number here is a **GUESS** (`MenaceTune` in `menace.h`, `WarnTune` in
`creatures.h`). Slice 1 is built; the later slices are not.

## Who it covers
Creatures with `habitat=cave` (tunnel lurker, lost miner, mineral ooze). One menace level per player, not saved.

## Noise sources
Only player noise with a cave creature within 48 m (GUESS) counts: menace += 5 x loudness (GUESS), and noises within
0.4 s count once, as the loudest. Menace falls 3 a second (GUESS).

| Source | Loudness (existing) | Menace (GUESS) |
|---|---|---|
| Footstep, by surface, pace, posture | about 0.4 walking on stone, less crouched | about 2 |
| Dig or swing stroke | 1.2 | 6 |
| Melee hit | 2.0 | 10 |
| Gunshot (firearm/energy launcher) | 3.0 | 15 |
| Explosion | 4.0 | 20 |

Not heard yet (later): machines, dropped items. Explosions are wired in
`Explosives_Explode` but nothing in the game triggers them yet.

## States
- **Calm**: the creature brain as before (idle, alert at a noise, chase), but a cave creature makes no alert call when it
  notices something: its alert call means only the warning.
- **Warn**: the first time a cave creature targets a player within 8 m (GUESS), it stops, faces them and calls for 2 s
  (GUESS) before it may attack. Backing off does not end the warning; being hit does. It warns again after 10 s without a
  target (GUESS), or when its target changes to a player it has not warned (it remembers four; once all four are taken nobody else is warned).
- **Attack**: as before.
- **Withdraw**: menace reaches the cap, 100 (GUESS). Creatures within 48 m of that player go back to their spawn floor and
  take no new target for 30 s (GUESS); noise then does not count, and the level starts again from 0. A hit one fights for
  5 s (GUESS), so a leaving creature is not a free kill.

## What the player sees and hears
No pop-ups. Warn: the creature stands and faces them, plays its alert call, and the caption (Subtitles) reads "The <name>
is agitated". Withdraw: it turns and leaves, with one of its idle calls. A ceiling drop keeps its own rattle.

## Multiplayer
The host keeps every player's menace and decides; clients get the movement and the calls, as for other creature events
(no protocol change). A creature near two players withdraws if either is at the cap.

## Later slices
1. More noise sources (machines, remote players' digging and hits).
2. A middle band (at 60, GUESS): more alert calls and creatures drifting toward the noise.
3. Body language for the warning and the retreat (pose, a distinct warning sound and caption), a longer ceiling-drop
   rattle, mouth creatures (scavengers).
4. Tuning from playtests; per-difficulty numbers.
