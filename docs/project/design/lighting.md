# Rendering and lighting

State: Shipped (features.md, 2026-12-08). Area: lighting.
Flag: none for the whole feature. Parts have off switches: RAYLIBGAME_LIGHT_GRID=0 (light grid, on when unset),
RAYLIBGAME_HDR=0, RAYLIBGAME_SKY_PHYS=0, RAYLIBGAME_SSAO=0, RAYLIBGAME_BLOOM=0, RAYLIBGAME_REVZ=0.
Tracking: #128 (graphics tracker), #1739 (light grid), #1576 (point-light shadows), #1617, #1618.
Open per features.md: #1576, #1924, #3041-#3043.

Sources (condensed here on 2026-12-08; the originals stay where they are):
- Issues #1739, #1576, #1617, #1618 and #128 (bodies and ruling comments); #128 sub-issue states; #1765, #1924,
  #3041-#3043 titles and states
- docs/notes/architecture.md, entries "Sky light", "HDR (#131)" and "Physical sky (#142)":
  [architecture.md](../../notes/architecture.md)
- docs/notes/decisions.md, rendering and shadow lines
- src/space/lightlevel.cpp and src/engine/scenetarget.cpp, only to check flag defaults

## What it is

How the world is lit and drawn: sun and sky light with cascaded shadows, a physical sky, an HDR scene target with
tonemapping, and placed lights (torches, lamps, campfires) that spread through a voxel light grid. Held and moving
lights stay true point lights. Quality settings (anti-aliasing, a render level) let low-end machines keep up.

## Design

Sun and sky
- Sun shadows use three cascades, near +-32 m, far +-200 m and wide +-2,000 m (#138; terrain and parts only), 2048
  each, with bilinear PCF and normal offset. shadow.glsl is shared and uses hardware compare. Grass casts no shadow.
- Sky light (architecture.md): `fragSky` from depth below the surface times a short-ray openness probe. Night light is
  the moonlit-sky ambient alone (moonlight scale 0.06). Within 40 m of the surface, cave mouths and shafts get at
  least 0.6 x (1 - depth/40 m) of their open sky.
- Physical sky (#142): Hillaire LUTs over an Earth-sized air shell give the sky and haze colour, 35% toward the old
  palette. On by default since 2026-11-18.
- HDR (#131): the scene target is RGBA16F. The composite decodes, applies auto-exposure that never brightens (nights
  stay as tuned), tonemaps with the default "knee" curve and re-encodes. Settings > Brightness offsets exposure by
  -1..+1 EV.

Placed lights: the light grid (#1739)
- Static lights fill a 1 m RGB grid, smoothed when sampled, with a smooth falloff. Light bends round corners and
  loses strength as it goes.
- Ranges: candles about 6 m, torches about 12 m, lamps about 20 m, big lights about 30 m (GUESS in the ruling).
- Crops and saplings need light; sky light counts. Creatures react to light. A light-level readout shows at the aimed
  spot.
- Held and dynamic lights stay point lights, drawn through Forward+ tiled culling (#139).

Point-light shadows (#1576)
- Cube shadow maps. Creatures and players cast shadows. #1739 narrowed cube shadows to the held light; the original
  ruling covered the held light plus the 3 nearest torches, lamps or campfires.

Graphics tracker (#128)
- Done: hemisphere ambient (#130), HDR and auto-exposure (#131), AO (#132), depth prepass (#133), GPU culling and Hi-Z
  (#134), reverse-Z (#135), far terrain shadows (#138), Forward+ (#139), bloom (#140), alpha-to-coverage (#141),
  atmospheric scattering (#142).
- Open: octahedral impostors for far trees (#136), screen-space contact shadows (#137). TAA for low-end machines, with a
  render-scale option, is built on staging (src/engine/taa.cpp; render scale #3383; ruled 2026-12-09, decisions.md "TAA and render scale"; the AA menu row is #3430, set by hand until then).
- Plan 6 GPU terrain (#143) and PBR detail maps (#151) are also under #128.

Quality settings
- Anti-aliasing (#1617, #1924): Off, FXAA, MSAA 2x, MSAA 4x, TAA (the fifth value; the default stays MSAA 2x), applied live.
- Render levels (#1618): level 2.75 is named Balanced.
- Foliage draw distances: grass 100 m, trees 2 km, bushes 300 m. Tree shadow casters use their own sets; trees are
  culled on the GPU.
- OpenGL 4.3 is required (#185).

## Decisions

- 2026-11-22 (#1576): cube shadow maps for point lights; creatures and players cast shadows (the recommendation had
  left them out). Later narrowed by #1739 to the held light only.
- #1739 ruling: static lights move to the 1 m light grid; held and dynamic lights stay point lights. Sky light seeded
  through cave mouths (#1739 PR 3) was deferred to #1765 on 2026-11-24.
- #1617 ruling: MSAA 2x is the default. It replaced the 4x default in the issue body.
- #1618 ruling: level 2.75 is named Balanced. It replaced "High (lighter)" in the issue body.
- 2026-11-18: physical sky on by default (architecture.md).
- decisions.md: reverse-Z (#135) and the terrain arena (#144) shipped with off switches; the Plan 11 rendering track
  (#1703) covers body-local shadows, particles and creatures; terrain cost (#1610) item 3 was dropped; staggering the
  far cascade was rejected.
- 2026-12-09 (miplands research #3331): build a sky-visibility and enclosure volume as the design for #1765; bounce
  light (#1013) and point-light shadows from the same volume (#1576) follow only if captures of it convince. Add TAA
  for low-end machines together with a render-scale option (#1924); this overrides the earlier "TAA is not planned".
- 2026-12-09 (#1924, decisions.md "TAA and render scale"): TAA is the fifth AA value, default stays MSAA 2x, no preset; Terrain detail Low forbids only MSAA (amends #302); render scale defaults to 100 %, no automatic lowering; judge the first TAA capture (phase B2) before upscaling (B4); no per-object motion vectors now.

## Build status and steps

| Step | State |
|---|---|
| Light grid (#1739) | Closed, playtest confirmed; on by default |
| Cave-mouth sky seeding (#1765) | Open |
| Point-light shadows (#1576) | Open; how much is merged is unknown |
| AA setting (#1617), render level name (#1618) | Closed |
| #128 sub-issues | All closed except #136 and #137 |
| Low-end laptop at 20-30 fps (#1924) | Open; TAA and render scale built on staging (ruled 2026-12-09); AA menu row #3430 pending |
| Bloom resolve filtering (#3041) | Open |
| Default-on env switches ignore off/false (#3042) | Open |
| GL hygiene: shader objects, sky LUT FBO, hizProg (#3043) | Open |

## Open questions

- Lighting-review leftovers listed for Dewey in decisions.md: ACES tonemapping (today's default is "knee"),
  hemisphere or SH ambient plus SSAO, and GGX shading.
- Light ranges per light kind are still marked GUESS in the #1739 ruling.
- Which part of #1576 is left after #1739 narrowed it (unknown).

## Not reached

- docs/notes/architecture.md entries for terrain and caves were skimmed only; capture switches are not copied here.
