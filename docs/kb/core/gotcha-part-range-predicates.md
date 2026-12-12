---
id: core.gotcha-part-range-predicates
title: Part predicates test enum ranges: a new part in the middle changes what it is
kind: gotcha
area: core
areas: [core, progression]
topics: [parts, enum-order]
sources: [src/engine/plots.h:IsMachine, src/engine/plots.h:IsRotationPart, src/engine/plots.h:IsMultiblockPart, src/engine/plots.h:IsRocketPart, src/engine/plots.h:IsShape, src/engine/plots.h:ClaimBannerTier]
paths: [src/engine/plots.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Symptom: a newly added part is silently treated as a machine (or not), as a rotation part, a rocket part or a shape.

Cause: the inline predicates in src/engine/plots.h compare enum ranges, for example `IsMachine`:
`(t >= Chest && t <= SteamMacerator) || (t >= OreWasher && t <= PrecisionAssembler) || ... || (t >= Bloomery && t <=
Wiremill) || (t >= TripHammer && t <= InfusionCoil) || ...`. Not every predicate is a pure range: `IsMultiblockPart` (`MbController..MbHatch`), `IsRocketPart`, `IsShape` (`t <= Beam8` or `Slab..Post`) and `ClaimBannerTier` (`ClaimBanner..ClaimBanner4`, tier = offset) compare ranges, but `IsRotationPart` (plots.h:99, #1614/#1734/#2071) is two ranges (Shaft..Windmill, SteamEngine..SteamLab) plus nine explicit `|| t == PartType::X` clauses (Bellows, SteamAssembler, Lathe, Wiremill, TripHammer, Mixer, RotarySieve, RotaryPump, BoreholeRig), and `IsMachine` (plots.h:97) mixes ranges with explicit FusionReactor, MassDriver, ManaSiphon, ManaDynamo. A new rotation machine therefore usually needs its own `|| t == PartType::X` clause, not a range extension.

What to do: append the new type before `Count` (`core.part-type-order`), then add it to each predicate it belongs to
with an explicit `|| t == PartType::X` (or extend the last range if it sits right after it). In the spec, name every
predicate the part must satisfy; a new machine that is not in `IsMachine` is not one.
