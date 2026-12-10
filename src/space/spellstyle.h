#ifndef SPELLSTYLE_H
#define SPELLSTYLE_H

// (#2779) The spell editor's and HUD's look in one place (plan: https://claude.ai/artifact/SWphKXfftHGiy3UezoLz5k, the user's
// ink-on-parchment ruling of 2026-11-30). No ImGui include: colours are packed as IM_COL32 packs them (ImU32, A B G R from the
// high byte), so they pass straight to ImDrawList; ImGui::ColorConvertU32ToFloat4 gives an ImVec4. Sizes are in em
// (ImGui::GetFontSize()), so every UI scale works. Icons: spellicons.h (tint them with kInk on parchment).

#include <cstdint>

namespace SpellStyle {

constexpr uint32_t Rgba(uint32_t r, uint32_t g, uint32_t b, uint32_t a = 255) { return (a << 24) | (b << 16) | (g << 8) | r; }

// The class colours, index = TokenClass (Root, Carrier, Effect, Modifier, Trigger, Multi, Control). Colour is never the only
// cue (#1432): each class has its icon ("class:<letter>") and its letter (kClassLetters), drawn on a seal that shows the
// colour as a wash over parchment (kWash). The plan's colour-vision table lists the pairs the letter and icon carry.
constexpr uint32_t kClassColour[7] = {
    Rgba(232, 181, 74),   // R Root     #E8B54A
    Rgba(79, 176, 240),   // C Carrier  #4FB0F0
    Rgba(232, 88, 42),    // E Effect   #E8582A
    Rgba(61, 190, 126),   // M Modifier #3DBE7E
    Rgba(183, 132, 240),  // T Trigger  #B784F0
    Rgba(242, 123, 184),  // X Multi    #F27BB8
    Rgba(154, 168, 186),  // K Control  #9AA8BA
};
constexpr char kClassLetters[8] = "RCEMTXK";
constexpr float kWash = 0.55f;                          // class colour's share over parchment on a seal
// A class seal's fill: kWash of the class colour over kParch.
constexpr uint32_t Wash(uint32_t c) {
    return Rgba((uint32_t)((c & 255) * kWash + 239 * (1 - kWash)), (uint32_t)(((c >> 8) & 255) * kWash + 227 * (1 - kWash)),
                (uint32_t)(((c >> 16) & 255) * kWash + 198 * (1 - kWash)));
}

// Parchment and ink: nodes, output pins, palette buttons, the HUD's slot plate and toasts
constexpr uint32_t kParch    = Rgba(239, 227, 198);    // #EFE3C6
constexpr uint32_t kParchDim = Rgba(224, 209, 172);    // #E0D1AC a parameter field's box
constexpr uint32_t kInk      = Rgba(42, 30, 20);       // #2A1E14 icons, names, letters (13.6:1 on kParch)
constexpr uint32_t kInkEdge  = Rgba(107, 86, 54);      // #6B5636 card edge, field edge, root pin numbers
constexpr uint32_t kSelected = Rgba(255, 255, 255);    // a halo just outside the card edge
constexpr uint32_t kError    = Rgba(217, 54, 43);      // #D9362B a node's error edge and its ✖ badge
constexpr uint32_t kBadWire  = Rgba(255, 90, 79);      // #FF5A4F an invalid wire, a cycle, the red rubber band
constexpr uint32_t kCanvas   = Rgba(15, 21, 31);       // #0F151F the canvas
constexpr uint32_t kGrid     = Rgba(24, 33, 46);       // #18212E its 1 em grid
// Wire types: told apart by pin outline (circle / square / triangle), pin icon and line style as well as colour
constexpr uint32_t kFlow     = Rgba(220, 230, 240);    // ● a single line
constexpr uint32_t kDeliver  = Rgba(242, 165, 65);     // ■ a double line, kDeliverGap apart
constexpr uint32_t kEvent    = Rgba(183, 132, 240);    // ▲ dashed

// Sizes (em unless marked px)
constexpr float kDimAlpha     = 0.45f;  // unreachable nodes, locked palette tokens
constexpr float kNodeRounding = 0.25f;
constexpr float kSealW        = 1.6f;   // the class seal on the node's left, full height
constexpr float kClassIcon    = 1.0f;   // on the seal; the letter 0.6 em high in its lower corner
constexpr float kLetterSize   = 0.6f;
constexpr float kTokenIcon    = 1.25f;  // after the seal (hidden while a param field shows), and in the palette
constexpr float kHudIcon      = 1.0f;   // the next step's carrier and effect on the HUD line
constexpr float kOutPin       = 1.0f;   // an output pin: a parchment seal in its type's outline (hit radius 0.6 em, spec)
constexpr float kPinIcon      = 0.76f;  // inside it: the target token's icon, or "pin:<type>" when free
constexpr float kInPin        = 0.6f;   // an input pin: the outline only, filled with the wire colour when wired
constexpr float kPinEdgePx    = 1.5f;
constexpr float kCardEdgePx   = 1.0f;   // 2 px selected (halo) or in error
constexpr float kWire         = 0.15f;  // x1.5 hovered, selected or invalid
constexpr float kDeliverGap   = 0.15f;  // between a deliver wire's two lines
constexpr int   kEventDashes  = 16;     // an event wire: bezier samples, every other segment drawn
constexpr float kWireTangent  = 0.4f;   // the bezier handles: x the horizontal gap, at least kWireTangentMin
constexpr float kWireTangentMin = 2.0f;

// HUD
constexpr float kPipSize = 0.35f, kPipGap = 0.2f;        // next step filled with kInk on the plate, others 1.5 px rings
constexpr float kBarW = 7.0f, kBarH = 0.3f, kBarBelow = 1.1f;  // the cast bar under the crosshair
constexpr uint32_t kBarTrack    = Rgba(0, 0, 0, 128);
constexpr uint32_t kBarWindup   = Rgba(255, 255, 255);   // fills from the left
constexpr uint32_t kBarDelay    = Rgba(154, 163, 174);   // drains toward the right edge
constexpr uint32_t kBarRecharge = Rgba(79, 141, 255);    // drains, a 1 px notch every 0.25 s
constexpr float kBarNotchSeconds = 0.25f;

} // namespace SpellStyle

#endif
