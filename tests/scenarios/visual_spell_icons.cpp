// visual/spell-icons (#2779): the spell UI's ink icons (resources/data/spellicons.txt) painted into their atlas, then laid
// out in ink on parchment at the sizes the plan uses: 1 em at the smallest UI scale (13 px), 16 px, 2 em (26 px) and 64 px,
// a row per size in file order, and the foci (wand, staff, scepter; plain and inscribed) from the item atlas at 26 and
// 64 px. The card is written to spell_icons_card.png in the working directory, for a look at the 13 px row (each glyph
// must read there). Magic on (RAYLIBGAME_MAGIC=1): the foci are magic items.
// Checks: the file loads; every class, pin, token, toast and lock key has a cell of its own; the six focus icons exist.
#include "scenario.h"
#include "itemicons.h"
#include "spellicons.h"
#include "spellstyle.h"
#include <raylib.h>
#include <string>

namespace {
Color FromRgba(uint32_t c) { return { (unsigned char)(c & 255), (unsigned char)((c >> 8) & 255), (unsigned char)((c >> 16) & 255), (unsigned char)(c >> 24) }; }
const char* kKeys[] = { "class:R", "class:C", "class:E", "class:M", "class:T", "class:X", "class:K", "pin:flow", "pin:deliver", "pin:event",
                        "root", "touch", "self", "burn", "chill", "heal", "light", "power", "range", "on_hit", "after", "twin",
                        "repeat", "echo", "if_hurt", "shock", "bleed", "poison", "if_creature", "lock", "toast:fizzle", "toast:backlash",
                        "toast:mana", "toast:refund" };
const char* kFoci[] = { "wand", "wand#inscribed", "staff", "staff#inscribed", "scepter", "scepter#inscribed" };

// One cell of an atlas image into the card at (x, y), s px square, tinted.
void Put(Image& card, const Image& atlas, Rectangle src, float x, float y, float s, Color tint) {
    Image cell = ImageFromImage(atlas, src);
    ImageResize(&cell, (int)s, (int)s); // a smooth downscale, as the mipmaps give
    ImageDraw(&card, cell, { 0, 0, s, s }, { x, y, s, s }, tint);
    UnloadImage(cell);
}
}

SCENARIO("visual/spell-icons") {
    s.tags = { "visual", "art", "magic" };
    s.world = ScenarioWorld::Sandbox;
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 40.0;
    s.step("the icons load and the card is written", 10.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        if (!c.check("spellicons.txt loads", SpellIcons_Init())) return true;
        for (const char* k : kKeys) c.check(std::string("a cell for ") + k, SpellIcons_Has(k));
        for (const char* f : kFoci) c.check(std::string("a focus icon ") + f, ItemIcons_Has(f));
        Image spell = LoadImageFromTexture(SpellIcons_Texture()), items = LoadImageFromTexture(ItemIcons_Texture());
        const Color parch = FromRgba(SpellStyle::kParch), ink = FromRgba(SpellStyle::kInk);
        Image card = GenImageColor(1500, 560, parch);
        float y = 16;
        for (float sz : { 13.0f, 16.0f, 26.0f, 64.0f }) {
            float x = 16;
            for (const char* k : kKeys) {
                if (x + sz > card.width - 16) { x = 16; y += sz + 8; }
                Put(card, spell, SpellIcons_Source(k), x, y, sz, ink);
                x += sz + (sz < 30 ? 10 : 12);
            }
            y += sz + 18;
        }
        float x = 16;
        for (const char* f : kFoci) {
            if (!ItemIcons_Has(f)) continue;
            Put(card, items, ItemIcons_Source(f), x, y + 38, 26, WHITE);
            Put(card, items, ItemIcons_Source(f), x + 32, y, 64, WHITE);
            x += 112;
        }
        c.check("the card is written", ExportImage(card, "spell_icons_card.png"));
        UnloadImage(card); UnloadImage(spell); UnloadImage(items);
        return true;
    });
}
