# Learned creature minds

State: Building (features.md, 2026-12-11: S1a merged; #3092-#3095 open). Area: research (owner of the first steps: Lighting and Graphics).
Flag: -. Tracking: #3089 (creature mind stack), #3091 (S1a motor action machine), #3092 (S1 Scavenger moves and
picker), #3093 (S2 sparring bot and gym tick), #3094 (pack danger memory), #3095 (adaptive pattern fighters and
bosses), #3075 (trained policies study), #3074 (LLM intent layer study), #3088 (foot IK, S0).

Sources (condensed here on 2026-12-08; the originals stay where they are):
- #3089 (creature mind stack) issue body and comments (backbone ruling, plan summary, Q1-Q8 answers, shipping fix)
- #3091, #3092, #3093, #3094, #3095 issue bodies
- #3075 (trained neural policies) and #3074 (LLM as slow intent layer for NPCs) issue bodies and comments
- docs/notes/decisions.md, "Rulings 2026-11-23 (user)", creature sim block (#1650 and its 2026-12-07 amendments)
- knowledge card lighting.creatures-brain (what the brain is today)

## What it is
One creature mind stack for every non-player creature and NPC, with levels of mind set by how sentient the creature
is: from simple needs and steering up to a language-model intent layer for sentient characters. A learned behaviour
backbone chooses what to do; the motor layer (paths, attack animations, telegraphs, parry windows, hit boxes) stays
hand-made so attacks stay readable. The user wants it to replace the "follow the player and hit it" style of today's
AI (#3089, 2026-12-07). The plan's rule is "verbs before brains": creatures first need several moves to choose between.

## Design
(source: #3089 body and comments, step issues, #3075, #3074)

Levels of mind (each creature has the layers its sentience allows):
0. Simple life: needs (hunger, fear, rest) and steering.
1. Animals: a movement and reaction policy; herds and flocks. Passive animals stay scripted (Q2).
2. Predators and fighters: a combat policy (flanking, feints, baiting a parry, retreat, adapting to the player's habits).
3. Cunning: squad roles and memory of the current fight.
4. Sentient: the LLM intent layer with goals, memory and speech (#3074).
5. Human-like: schedules, jobs, relationships, an economy (#3079), faction memory. Deferred (life sim, step S10).
   Ruling 2026-12-11 (decisions.md "Cross-route rules, the world, quests"): NPC towns and their economy exist from
   world start; town v0 (#3818 (NPC town v0 at world start)) runs 5-10 townsfolk on the settler-lite body and schedule
   (#3776) with a fixed-price stall and a quest board until #3079's market replaces the prices. Natives stay gone.

Far creatures become population numbers per region (food chains, migration), fitting #1740 and #1650.

Today: `Brain_Step` (src/space/creatures.cpp) is a pure, unit-tested hand-written state machine with moods Idle,
Wander, Alert, Chase, Attack, Retreat, Flee, Sleep. It gives a creature one move and also owns the attack timing (windUp 0.5 s, cooldown 1.2 s by default). A motor action machine is now on staging (S1a, #3091, merged: creatures.h has MotorState motor; src/space/creatures.cpp), so a learned layer has moves to choose between; card lighting.creatures-brain describes the pre-S1a brain.

Learned backbone:
- First a scripted weighted picker (S1); then a search over its weights (CMA-ES); then PPO as a go/no-go. A neural
  policy replaces the searched picker only by winning a blind A/B (three blind A/B sessions per learned candidate).
- Combat policy input: distances, angles, health, stamina, the player's attack phase, cover. Output: a move (strafe,
  attack type, block, dodge, retreat). Trained with reinforcement learning in the headless game, first against
  scripted opponents, then against itself; imitation from the user's play is an option (#3075).
- Cost: 200 creatures x a 64-64-16 network is about 1 M multiply-adds per tick, under 0.1 ms on one core (guess).
  The model file is tens of KB. Runtime: a small hand-written MLP (or the #3104 runtime).
- PPO needs the headless gym to run about 500x real time (guess; S2 measures it).
- In multiplayer the host runs it (#334), so float differences between CPUs do not matter. It never touches the
  deterministic factory or belt sims.
- Difficulty changes reaction delay, randomness and aggression, not only damage; difficulties should feel different.
  Injected mistakes and capped accuracy are the controls; the scripted fighter is the fallback.

Adaptation:
- Dumb creatures adapt within one fight only.
- Packs and herds keep a per-region danger memory (#3094): it rises with pack deaths, kills by players, player
  presence and buildings, decays over time and is saved. Routes, dens and spawns avoid high-danger regions, so settled
  areas thin out and recover when players leave. Population-level memory, not runtime learning. Region size, decay
  and weights are guesses; the host keeps the map in multiplayer.
- Pattern fighters and bosses (ooze, sentinel, shade, the Lost Miner #1227, bosses) keep scripted phases and
  telegraphs, but vary order, timing and mix with seeded randomness, react to habits within a fight, and a boss
  remembers per world how it was beaten and leans against that next time, within limits. Telegraphs and parry
  windows never change (#3095).
- Feints keep a minimum gap before a real wind-up so the 0.15 s parry window (#1776) stays fair (#3092).

LLM layer (#3074, step S8): a slow intent layer above the decision/motor split, async every few seconds to minutes,
never inside the creature budget. Output decoded under a grammar (goal from a fixed list, target ids, optional line);
behaviour code carries it out and the game checks every action against its rules. With no model or the setting off, a
scripted picker chooses. Proposed layering: faction and settlement minds decide slowly (about one decision per game
day); squad leaders and named characters use a small model for dialogue, threats and bargaining; grunts stay on
behaviour and squad code; dumb undead get fixed drives only. It waits for NPCs (#171); only the #3074 cost study runs
now. The model itself runs on the in-game stack (see model-runtime.md).

Budget: 200 active within 300 m, 30 engaged, 2 ms mean / 4 ms p99 on the user's PC (#1650, still holds).

## Decisions
- 2026-11-23 (user, #1650): 200 active / 30 engaged; 2 ms mean / 4 ms p99. Its decision layer (behaviour trees or
  utility AI) is replaced by the next ruling.
- 2026-12-07 (user, #3089): a learned behaviour backbone (#3075) replaces behaviour trees and utility AI as the
  decision layer; behaviour trees stay as the fallback. Motor layer stays hand-made; the budget still holds.
- 2026-12-07 (user, #3089 plan Q1-Q8):
  - Q1: the PPO trainer runs as Python on deweyserver or on the user's PC (hidden, low priority, with the slot, never
    during a playtest); an exception to "no Python" for this trainer only.
  - Q2: passive animals stay scripted.
  - Q3: dumb creatures adapt within a fight only; packs learn over time to avoid areas players occupy (#3094).
  - Q4: difficulty also changes reaction delay, randomness and aggression.
  - Q5-Q7: accepted as recommended (decisions.md: three blind A/B sessions per learned candidate; the LLM runs on the
    CPU by default, GPU opt-in; a scripted picker with searched weights counts as the learned backbone).
  - Q8: pattern fighters and bosses stay partly scripted but adapt, so they cannot be learned once and farmed (#3095).
- 2026-12-07 (user): creature movement looks stiff (feet float and slide); procedural foot IK (#3088) comes first, a
  learned movement controller only if that still looks wrong.
- 2026-12-08 00:05 (user): every model the game uses, policy nets included, ships in the install; the scripted
  fallback stays for "off" and failures. This replaces Q6's "weights an optional download".

## Build status and steps
Issue states from gh api on 2026-12-11; the motor action machine is on staging (creatures.h MotorState; S1a merged).

| Step | What | Issue | State |
|---|---|---|---|
| S0 | Foot IK, stride-matched swing, body tilt to slope | #3088 | open |
| S1a | Motor action machine, no behaviour change; all `creatures_*` scenarios pass unchanged | #3091 | merged (PRs #3226 #3273, closed 2026-12-10) |
| S1 | Cave Scavenger moves (circle, back off, heavy, feint or dodge) with telegraphs; weighted picker; fight logging | #3092 | open, needs S1a |
| S2 | Sparring bot entity, headless gym tick, speed measurement | #3093 | open, needs S1 |
| - | Weight search over the picker (CMA-ES) | - | not filed (unknown) |
| S6 | PPO go/no-go behind blind A/B playtests | - | not filed (unknown) |
| S8 | LLM intent layer; cost study first | #3074 | open (study) |
| S10 | Life sim | - | deferred |
| - | Pack danger memory | #3094 | open |
| - | Adaptive pattern fighters and bosses (needs S1a) | #3095 | open |

Owners: S1a, S1, #3094, #3095 Lighting and Graphics (Art for poses in S1); S2 UI/UX and Adventure with Tools and CI.
#3089 comment of 2026-12-08 07:19: no open user questions remain in the mind stack.

### Difficulty x mind features (#3294)
`resources/data/mind_difficulty.txt` has one row per difficulty (peaceful, easy, normal, hard); the mind level never changes with it (rule R4). All values GUESS:

| Feature | Easy | Normal | Hard |
|---|---|---|---|
| `cunning_cap` (x on the mind level's cap) | 0.5 | 1 | 1 |
| `habit_cap` (per-habit shift cap) | 1.25 | 1.5 | 2 |
| `habit_evidence` (events for full confidence) | 5 | 4 | 2 |
| `habit_tau` (s, decay time constant) | 10 | 20 | 30 |
| `aim_sigma` (deg, 1 sigma) | 6 | 3.5 | 2 |
| squad tokens (`tokens_delta`, `tokens_big_bonus` at 4+ members) | -1 | 0 | +1 at 4+ |

Normal equals what shipped before (habit cap 1.5, 4 events, tau 20 s); the plan's x1.6 and 3 events were not taken so Normal does not move. The table is applied once per world difficulty: `AllMut()` resolves each row (`MindDiff_Apply`), like `Difficulty_Apply`. A row's `squadtokens@<difficulty>=` or `cunning@<difficulty>=` exception wins over the table. `game.exe --gym-mind-difficulty --gym-creature <id>` prints the measured features per difficulty and exits 1 unless they are ordered.

## Open questions
- #3094: region size, decay rate and weights (guesses), and whether danger differs per species (a predator could be
  drawn to it). Asked in #3094.
- Steps S3-S5, S7 and S9 of the plan are not described in the sources read here.

## Not reached
Share notes are not readable from here:
- `Z:\claude-media\notes\research\2026-12-07-creature-mind-stack-plan.md` (the plan; sections 10 and 14)
- `Z:\claude-media\notes\research\creature-mind-stack.md` (cited in the issues as 2026-12-07-creature-mind-stack.md)
- `Z:\claude-media\notes\research\llm-npc-minds.md` (cited as 2026-12-07-llm-npc-minds.md)
- `Z:\claude-media\notes\research\creature-foot-ik.md`
