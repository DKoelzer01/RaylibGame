---
id: lighting.contract-progression
title: Contract: Lighting and Progression (machines, anvil, magic)
kind: contract
area: lighting
areas: [lighting, progression]
topics: [factory, machines, magic, items]
sources: [src/space/machinemodels.h:MachineLook_Of, src/engine/composed.h:Composed_AnvilStrike, "docs/notes/decisions.md Rulings 2026-11-19 to 2026-11-22", "CLAUDE.md Sessions", "#2773", "#2879", "#2771", "#1001"]
paths: [src/space/machinemodels.h, src/engine/composed.h]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b5be3c6c lighting-verify
status: draft
---
**Progression owns** the factory (machines, belts, recipes, power), the ladder, research, the anvil as a station, and magic's crafting, machines and essence logistics. **UI/UX and Adventure owns** spells, rituals and the adventure side of magic. **Lighting owns** how all of it looks, plus item data and composed items themselves.

**Machines.**
- Progression provides three facts per machine: working, stalled, unpowered. Lighting maps them with `MachineLook_Of` and draws (`lighting.machine-looks`). Lighting does not decide what "blocked" means.
- Factory slots refuse items with data, except an assembler in Disassemble mode (ruling 2026-11-22); chests hold them for players.

**Composed items and the anvil.**
- Lighting's `composed.h` defines classes, stats and records; hand forging at the anvil produces the quality (75-130 %, `kComposedQualityMin`/`Max`; grades by `Forge_Grade`); machines make 100 %. Striking needs a held hammer of at least the metal's tier (`Composed_AnvilStrike`).
- Disassembly returns raw materials, scaled by tier yield and remaining durability.

**Magic visuals (tracking issue #2769).**
- Gameplay calls Lighting's entry points: `SpellFx_Deliver(code, body, local)` (`body` a `Planetoid`, `local` body-local), `SpellFx_WindUp`, `WardFx_Dome`, `WardFx_Rune`, the projectile core for bolts.
- Effect looks are data (`resources/data/spellfx.txt`), keyed by the effect codes the spell grammar defines. A new code needs a row, or `SpellFx_Deliver` returns false.
- World taint: Progression's side defines the taint cells (#2879); Lighting's visual tells (#2771) read them and are colour only. From the handoff: 32 m cells; not verified in code.

**Change rule:** a new machine state, effect code or item key is agreed across the boundary first (issue comment), then each side changes its own files.
