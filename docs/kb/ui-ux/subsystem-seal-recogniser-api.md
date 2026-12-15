---
id: ui-ux.subsystem-seal-recogniser-api
title: "Seal recogniser API: AnalyzeSeal strokes -> SealAnalysis, bands, tier ring cap, SynthesizeSeal for tests"
kind: subsystem
area: ui-ux
topics: [magic, glyphs, seals]
sources: [src/space/sealrecognizer.h, src/space/sealrecognizer.cpp, "#3793"]
paths: [src/space/sealrecognizer.h, src/space/sealrecognizer.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 4ecf5285 kb-uiux-triage-3893f
status: draft
---
**What it is:** the seal recogniser (src/space/sealrecognizer.h/.cpp) reads hand-drawn spell seals from stroke point lists (`using Stroke = std::vector<Vector2>`), no image processing; each glyph is classified with the $P point-cloud recogniser. Entry point: `SealAnalysis AnalyzeSeal(const std::vector<Stroke>& strokes, int tier = 3)`.

**SealAnalysis:** ring (a RingFit: roundness, coverage, closure, quality, all 0..1); glyphs (vector of GlyphMatch: sign, score, polarR = distance from the ring centre in units of the ring radius R, angleDeg); core and verb (indices into glyphs, -1 none); modifiers (vector of indices, drawing order); ringCount; dots (small circles inside the ring); quality (0..1 = ring quality times core match); problem (string, "" = valid).

**Bands and cap:** by polar radius in units of R: sigil core below 0.30, verb 0.30 to 0.55, modifier at or above 0.55. Ring cap per tier: T1 one ring, T2 two, T3 three; rings are the verb plus the modifiers, and exceeding the cap is reported as a problem. Problem strings include "No seal ring: draw a closed circle around your signs" and "The seal has no core sign at its centre".

**Vocabularies:** SigilSigns() returns the aspect ids of resources/data/aspects.txt; VerbSigns() and ModifierSigns() likewise, the modifiers placeholders pending art direction.

**Tests:** unit tests live in the same file under the RAYLIBGAME_UNIT_TESTS guard (Vocabulary, RecognizesEachSigil, RecognizesEachModifier, VerbBandRecognised, RoughDrawingStillPasses, DotsCountedAsPower, QualityRewardsCleanDrawing, InvalidInputReportsProblem, TierRingCap). SynthesizeSeal draws a seal procedurally (core, verb, modifiers, dots, sloppiness) for those tests.
