---
id: progression.contract-machine-status-no-disabled-state
title: MachineStatus has no disabled state; player settings are separate machine fields such as the assembler mode
kind: contract
area: progression
topics: [factory, machines, status]
sources: [src/engine/factory.h, src/engine/factory.cpp, "#1271", "#1427", "#2071"]
paths: [src/engine/factory.h, src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b coordinator-15-kbp1
status: draft
---

The MachineStatus enumerators in src/engine/factory.h are Idle, Working, NoPower, Overvoltage, OutputFull, NoFuel, NoLoad, NoWater, then the tail NoDeposit, Depleted, TooClose, which the header's "#2071" comment ("a drill's") covers. There is no Disabled value. MachineStatusName in src/engine/factory.cpp maps each enumerator to a status string: "idle", "working", "no power", "overvoltage: refuses power", "output full", "no fuel", "no load (fire banked)", "no water", "no deposit in reach", "depleted", "too close to another drill".

Player settings are separate per-machine fields: the recipe pick and alternate (`SetPick`, `SetAlt`), a campfire's `FireState` (`kFireOut`: put out, no burn, no cooking), an anvil's Quick forge (`SetQuickForge`), and the mode: Machine::mode (uint8_t, default 0; on an assembler 0 assembles, 1 disassembles; on an anvil 1 is a re-forge; #1271 L6c, #1427, #1613). Factory::SetMode(uint64_t bodyId, uint32_t plotId, int part, int mode) queues an ItemMsg of kind 14 carrying the mode. Factory::Accepts(PartType type, const std::string& item, int mode = 0) consults Disassembles for the item instead of the recipe tables when mode == 1 and the part is PartType::LvAssembler. A saved "mode" tag is clamped to 0..1 when the machine loads. MachineView::mode (uint8_t, default 0) carries it in the published view.
