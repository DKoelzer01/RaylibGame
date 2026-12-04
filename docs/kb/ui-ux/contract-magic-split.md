---
id: ui-ux.contract-magic-split
title: Contract - who owns which part of magic and spells
kind: contract
area: ui-ux
areas: [ui-ux, progression, lighting, water, art]
topics: [magic, spells, contract, ownership]
sources: ["CLAUDE.md Sessions and coordination (Magic split, user 2026-11-23)", "decisions.md Spell grammar phases 2-7 U3 (2026-11-30, #2578)", src/space/spellcarriers.h, src/space/spelleffects.h, tools/ci/scenario_owners.txt, "#2782"]
paths: [src/space/spellcarriers.h, src/space/spelleffects.h, tools/ci/scenario_owners.txt, docs/notes/decisions.md]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b5be3c6c ui-ux-verify
status: draft
---
Magic (#1001) is split by feature (user, 2026-11-23): **spells, rituals and the adventure side belong to UI/UX and Adventure; crafting, machines and essence logistics belong to Progression.**

For the spell grammar (#2578, ruling U3, 2026-11-30):
- **UI/UX** builds phases 2-7: tokens, graph, compiler, interpreter, cast host, editor, wire messages, spell scenarios.
- **Lighting and Graphics** owns the projectile core (`projectiles.h`, `projectiles.txt`), the fold mask, the material table and the creature impulse. A bolt is a shot of that core; `spellcarriers` only translates its end into a carrier end. Do not fork projectile physics into spell code.
- **Water** owns the fluid adapter (spells that touch fluids go through it; see `water.contract-gameplay-queries`).
- **Progression** owns essence items, `magicmachines`, `potions`, `transmute`, `alchemy`.
- **Art** owns the looks: projectile, impact and cast-hand looks by element are issue #2782 (Spell UI look 4), and phase 7 looks and sounds wait on it.

**Seams in code:** effects are registered by key (`SpellEffects_Register`), so another area can add a handler without touching the compiler; the interpreter reaches the world only through `SpellWorldApi`; visuals are data rows in `resources/data/spellfx.txt`.

**Routing quirk:** `tools/ci/scenario_owners.txt` sends every `magic/*` scenario failure to Progression, including the spell scenarios UI/UX wrote; `ui/spell-editor` and `net/magic-state` go to UI/UX. Ask the coordinator when ownership of a red `magic/spell-*` scenario is unclear.

Damage from spells to players follows the combat rules (pvp setting, teams, claims: `ui-ux.decision-spells`).
