---
id: lighting.decision-gameplay-rulings
title: Gameplay rulings: parry, composed items and the anvil, creature budget and lifecycle
kind: decision
area: lighting
topics: [combat, parry, composed, tools, anvil, creatures, spawning]
sources: ["docs/notes/decisions.md Rulings 2026-11-24 (user)", "docs/notes/decisions.md Rulings 2026-11-19 to 2026-11-21 (user)", "docs/notes/decisions.md Rulings 2026-11-22 (user)", "docs/notes/decisions.md Rulings 2026-11-23 (user)", "docs/notes/incidents.md 2026-11-22", "#1776", "#1449", "#1613", "#1650", "#1740"]
paths: []
confidence: doc-derived
supersedes: [lighting.decision-combat-parry, lighting.decision-composed-rulings, lighting.decision-creature-rulings]
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
Parry: an RMB tap parries, holding blocks; the window shows as a draining bar at the left edge: decisions.md "Rulings 2026-11-24 (user)", Combat (#1776, #1777). Card: `lighting.combat-melee-defense`.
Composed items: all tools and weapons are composed (one item per class, data on the copy, #1449); disassembly returns the raw materials of the parts, scaled by tier yield and remaining durability, never the parts (incidents.md 2026-11-22 corrected a wrong note); belts and machines refuse items with data except an assembler in Disassemble mode: "Rulings 2026-11-19 to 2026-11-21", Weapons. Anvil quality 75-130 % with grades, machines make 100 % (#1613): "Rulings 2026-11-22". No taking apart in the tool window (#1723): "Rulings 2026-11-23". Cards: `lighting.composed-tools`, `lighting.item-data`.
Creatures: at most 200 minds decide per frame, 30 of them engaged, within a 2 ms AI budget (MindSched, #3689; the #1650 distance tiers and 2 Hz far sends are gone; see `lighting.switch-creature-ai`), 2 ms mean / 4 ms p99 on the user's PC; cave creatures spawn only with a player underground, 24-64 m away, unseen, in the dark, and are removed beyond ~96 m (only tamed, named, guardian and boss creatures persist) (#1740): "Rulings 2026-11-23". Card: `lighting.creature-spawning`.
