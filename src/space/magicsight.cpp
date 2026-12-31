#include "magicsight.h"
#include "spellsounds.h"
#include "menus.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cctype>
#include <cstdlib>
#include <cstring>

// ---- The rules (pure) ----

float MagicSight_Range(const MagicPlayerState& s) {
    static const float kRange[3] = { 50.0f, 150.0f, 400.0f }; // the doc's attunement steps (guess)
    return kRange[std::clamp(s.sightTier, 0, 2)];
}

float MagicSight_ShownPool(float pool, int pendingSpentTenths) { return std::max(0.0f, pool - (float)std::max(0, pendingSpentTenths) / 10.0f); }
float MagicSight_Reserved(const MagicPlayerState& s) { return s.sight && s.shown ? kSightReserve * s.poolMax : 0.0f; }
float MagicSight_Available(const MagicPlayerState& s) { return std::max(0.0f, s.pool - MagicSight_Reserved(s)); }

bool MagicSight_Learn(MagicPlayerState& s) {
    if (s.sight) return false;
    s.sight = true;
    return true;
}

bool MagicSight_SetShown(MagicPlayerState& s, bool on) {
    s.shown = s.sight && on;
    return s.shown == on;
}

float MagicSight_StudyValue(const MagicPlayerState& s, const std::string& type) {
    const auto it = s.studied.find(type);
    const int n = it == s.studied.end() ? 0 : it->second;
    return std::max(0.1f, powf(0.5f, (float)n));
}

float MagicSight_Study(MagicPlayerState& s, const std::string& type) {
    const float v = MagicSight_StudyValue(s, type);
    ++s.studied[type];
    return v;
}

void MagicSight_Regen(MagicPlayerState& s, float dt, float flow) {
    const float rate = 0.5f * (1.0f + 3.0f * std::clamp(flow, 0.0f, 2.0f)); // pool a second (guess): 0.5 off the lines, up to 3.5 on a node
    s.pool = std::min(s.poolMax, s.pool + rate * std::max(0.0f, dt));
}

std::string MagicSight_SaveText(const MagicPlayerState& s) {
    std::string out;
    char buf[200];
    if (s.sight || s.sightTier || s.throughRock) {
        snprintf(buf, sizeof buf, "magic_sight %d %d %d %d\n", s.sight ? 1 : 0, s.shown ? 1 : 0, s.sightTier, s.throughRock ? 1 : 0);
        out += buf;
    }
    snprintf(buf, sizeof buf, "magic_pool %.3f %.3f\n", s.pool, s.poolMax);
    out += buf;
    if (s.found) out += "magic_found 1\n"; // (#1250)
    if (s.strain > 0.0f || s.burden > 0.0f || s.wardingCharm) { // (#1255)
        snprintf(buf, sizeof buf, "magic_burden %.3f %.3f %d\n", s.strain, s.burden, s.wardingCharm ? 1 : 0);
        out += buf;
    }
    if (s.forbidden.taint > 0.0f) { // (#3799)
        snprintf(buf, sizeof buf, "magic_taint %.3f\n", s.forbidden.taint);
        out += buf;
    }
    for (const auto& [id, v] : s.aspects) { // (#1251)
        if (v <= 0.0f || id.empty() || id.find_first_of(" \t\r\n") != std::string::npos) continue;
        snprintf(buf, sizeof buf, "magic_aspect %s %.3f\n", id.c_str(), v);
        out += buf;
    }
    for (const auto& [type, n] : s.studied) {
        if (n <= 0 || type.empty() || type.find_first_of(" \t\r\n") != std::string::npos) continue;
        snprintf(buf, sizeof buf, "magic_studied %s %d\n", type.c_str(), n);
        out += buf;
    }
    return out;
}

bool MagicSight_LoadLine(MagicPlayerState& s, const char* line) {
    int a = 0, b = 0, tier = 0, rock = 0, n = 0;
    float pool = 0.0f, poolMax = 0.0f;
    char type[160] = {};
    if (sscanf(line, "magic_sight %d %d %d %d", &a, &b, &tier, &rock) == 4) {
        s.sight = a != 0; s.shown = s.sight && b != 0; s.sightTier = std::clamp(tier, 0, 2); s.throughRock = rock != 0;
        return true;
    }
    if (sscanf(line, "magic_pool %f %f", &pool, &poolMax) == 2) {
        s.poolMax = std::max(1.0f, poolMax);
        s.pool = std::clamp(pool, 0.0f, s.poolMax);
        return true;
    }
    if (sscanf(line, "magic_studied %159s %d", type, &n) == 2) { if (n > 0) s.studied[type] = n; return true; }
    if (sscanf(line, "magic_found %d", &n) == 1) { s.found = n != 0; return true; } // (#1250)
    if (float st = 0.0f, bu = 0.0f; sscanf(line, "magic_burden %f %f %d", &st, &bu, &n) == 3) { // (#1255)
        s.strain = std::clamp(st, 0.0f, 100.0f); s.burden = std::clamp(bu, 0.0f, 100.0f); s.wardingCharm = n != 0;
        return true;
    }
    if (float t = 0.0f; sscanf(line, "magic_taint %f", &t) == 1) { s.forbidden.taint = std::clamp(t, 0.0f, 100.0f); return true; } // (#3799)
    if (sscanf(line, "magic_aspect %159s %f", type, &pool) == 2) { if (pool > 0.0f) s.aspects[type] = pool; return true; } // (#1251)
    return false;
}

// ---- The game: the local player's key, studies, pool, look and HUD ----

#include "magic.h"
#include "manafield.h"
#include "animals.h"
#include "envflag.h"
#include "gameui.h"
#include "playerinput.h"
#include "playersession.h"
#include "terraintool.h"
#include "voxel.h"
#include "world.h"
#include "magicdiscovery.h" // (#1250) the Arcane line's study steps
#include "magicmachines.h"  // (#2772) the siphon streams
#include "survival.h"       // QuestBook_Count
#include "tome.h"           // (#1251) aspects from studies, the team's pages
#include "burden.h"         // (#1255) strain and burden
#include "shrine.h"         // (#2402) the ward
#include "ritual.h"
#include "burdensymptoms.h" // (#2403) shimmer and wisp
#include "spellhost.h"      // (#2596) the cast host
#include "buildtool.h"      // Focus_CastsRmb
#include "foci.h"
#include "net.h"            // gNetRole
#include "simclock.h"       // SimTick
#include "mana.h"
#include "combat.h"         // DamageEvent
#include "playerrecord.h"   // Teams_Of, PlayerId_Local: the local team
#include "worldtypes.h"
#include "focusbooks.h"     // (#2597) a client's mirrored programs
#include "hotbar.h"
#include "inventory.h"
#include "netclient.h"      // (#2597) a joined client's cast
#include "researchtab.h"    // (#2598) the HUD's spell plate: the team whose tome compiles it
#include "research.h"       // (#3666) kInsightPerStudy
#include "researchlabs.h"   // (#3666) a study gives research insight
#include "spelleditor.h"    // SpellEditor_HudLine
#include "spellfx.h"        // (#2770) the wind-up ring and the cast flash
#include "spellicons.h"
#include "spellplans.h"
#include "spellstyle.h"

#include <raylib.h>
#include <raymath.h>

namespace {
    float held = 0.0f;        // s the key has been down
    bool wasDown = false;
    std::string target, targetName; // what is being studied
    float progress = 0.0f;
    bool studiedThisHold = false;

    Planetoid* StartPlanet(Scene& world) { return world.objects.empty() ? nullptr : dynamic_cast<Planetoid*>(world.objects[0].get()); }

    // The cast (#2596): the slot of the held focus the cast key uses, and the last host event the HUD handled.
    int castSlot = 0;
    uint32_t lastEventSeq = 0;

    // (#3911) A joined client's mirror of the host deck's step: SpellHost_Deck lives on the host, fed by seq.
    // The last request sent. The deck takes its focus only when the host starts the wind-up: a refusal leaves the host's deck.
    struct ClientAsk {
        uint32_t seq = 0;
        int slot = -1;
        uint32_t book = 0;
        std::string item;
    };
    struct ClientDeck {
        ClientAsk ask;
        uint32_t seq = 0;         // the accepted request it advances on (0: none yet)
        int slot = -1;            // focus identity, checked as HeldSpellLine checks the deck
        uint32_t book = 0;
        std::string item;
        int pos = 0, steps = 0;  // the host deck's step now, and the program's step count
        bool valid = false;      // the host has accepted a request
        void Reset() { *this = ClientDeck(); }
    };
    ClientDeck gClientDeck;

    // Does the mirror name the focus HeldSpellLine shows?
    bool ClientDeck_Matches(const ClientDeck& d, int slot, uint32_t book, const std::string& item) {
        return d.valid && d.slot == slot && d.book == book && d.item == item;
    }

    // One CastResult: WindupStarted of the asked request names its focus and step; Cast/Fizzle of the accepted one
    // advance pos by 1, wrapping (Deck_Finish); the rest leave the deck unchanged.
    void ClientDeck_Feed(ClientDeck& d, const MsgCastResult& m) {
        switch ((NetCastOutcome)m.outcome) {
            case NetCastOutcome::WindupStarted:
                if (d.ask.seq == 0 || m.seq != d.ask.seq) return;
                d.seq = m.seq; d.slot = d.ask.slot; d.book = d.ask.book; d.item = d.ask.item;
                d.pos = m.pos; d.valid = true;
                break;
            case NetCastOutcome::Cast:
            case NetCastOutcome::Fizzled:
                if (d.seq == 0 || m.seq != d.seq) return;
                if (m.steps > 0) { d.steps = m.steps; d.pos = (m.pos + 1) % (int)m.steps; }
                break;
            default: break;
        }
    }

    // (#2598) The held focus's spell in the cast slot as the HUD plate shows it; false: no focus held. `known`: its program
    // compiles with the team's tome (or the slot is empty).
    bool HeldSpellLine(SpellHudLine& line, bool& known) {
        if (!SpellHost_EnsureTables()) return false;
        const PlayerSession& ses = LocalSession();
        const InvSlot& heldItem = ses.inventory.grid()[Inventory::kGrid + ses.hotbar.selected];
        const int type = heldItem.empty() ? -1 : Foci_Find(heldItem.id);
        if (type < 0) return false;
        const FocusType& ft = Foci_Types()[type];
        const uint32_t book = Focus_BookId(heldItem.data);
        const std::string program = castSlot < ft.slots ? Focus_Program(ft, book, castSlot) : std::string();
        const auto plan = program.empty() ? nullptr : SpellPlans_Get(type, program, Tome_Team(ResearchTab_Team()), EnvFlag("RAYLIBGAME_MAGIC_ALL"));
        // The step the next cast runs: the host's deck knows it; a joined client mirrors it (#3911).
        int pos = 0;
        if (gNetRole == NetRole::Client) {
            if (ClientDeck_Matches(gClientDeck, castSlot, book, heldItem.id)) pos = gClientDeck.pos;
        } else if (const FocusDeck* deck = SpellHost_Deck(kSpellLocalCaster);
                   deck && deck->slot == castSlot && deck->book == book && deck->item == heldItem.id) pos = deck->pos;
        line = SpellEditor_HudLine(castSlot, plan.get(), pos);
        known = plan || program.empty();
        return true;
    }

    // (#2770) The wind-up ring's glyphs: the carrier and effect tokens of the step being wound up.
    std::vector<std::string> WindGlyphs() {
        std::vector<std::string> keys;
        SpellHudLine line;
        bool known = false;
        if (!HeldSpellLine(line, known)) return keys;
        const auto& tokens = SpellTokens_All();
        for (const int tok : { line.carrier, line.effect })
            if (tok >= 0 && tok < (int)tokens.size()) keys.push_back(tokens[tok].id);
        return keys;
    }

    // (#5254) The wind-up's sound, and the mana kind it was voiced by, which the release keeps (the deck has moved on by then).
    int gCastSoundKind = -1;
    void CastWindupSound(int windupMs) {
        SpellHudLine line;
        bool known = false;
        gCastSoundKind = HeldSpellLine(line, known) ? SpellSound_KindOfToken(line.effect) : -1;
        SpellSounds_Windup(gCastSoundKind, windupMs);
    }

    // (#3698) named one-line cast refusals.
    const char* const kDeadLine = "Dead: you cannot cast right now.";
    const char* const kNoFocusLine = "NoFocus: no focus in hand.";
    const char* const kEmptySlotLine = "EmptySlot: that slot is empty.";
    const char* const kBusyLine = "Busy: the focus is still recharging.";
    const char* const kInvalidLine = "Invalid: this spell no longer works with your tome.";
    const char* const kInterruptedLine = "Interrupted: the cast was interrupted.";
    const char* const kFizzledLine = "Fizzled: the spell frays and fizzles.";
    const char* const kNoManaLine = "NoMana: not enough mana.";
    const char* const kNoManaBurdenLine = "NoMana: your burden makes this spell cost more than your pool holds.";
    // DeckReason 0-5 (spelldeck.h:12); None -> "".
    std::string DeckRefusalLine(DeckReason r) {
        static const char* const lines[] = { "", kDeadLine, kNoFocusLine, kEmptySlotLine, kBusyLine, kInvalidLine };
        return (int)r < 0 || (int)r > 5 ? std::string() : std::string(lines[(int)r]);
    }

    // (#3698) As DeckRefusalLine, but an Invalid spell names the compile error: the same program and tome compile here.
    std::string CastRefusalLine(DeckReason r, int focusType, const std::string& program, const TomeState& team, bool allTokens) {
        if (r == DeckReason::Invalid) {
            std::vector<SpellIssue> issues;
            SpellPlans_Get(focusType, program, team, allTokens, &issues);
            const std::string line = Spell_ErrorLine(issues);
            if (!line.empty()) return line;
        }
        return DeckRefusalLine(r);
    }

    // (#2597, spec 5.2) A joined client's cast: nothing is predicted. The press sends a CastRequest through the client's gate
    // (NetClient_Cast: one request a cast, however long the key is held) and starts the wind-up bar; the server's CastResults
    // drive the bar and the same toasts the offline game shows. The held focus and its programs come from the client's copy of
    // its inventory and the mirrored focus books.
    void ClientCastUpdate(const PlayerInput& in) {
        if (!gNetClient || gNetClient->state != NetClient::State::Joined || !SpellHost_EnsureTables()) {
            if (!gNetClient) gClientDeck.Reset(); // (#3911) the client left: the mirror goes with it
            return;
        }
        NetClient& c = *gNetClient;
        PlayerSession& ses = LocalSession();
        std::string item, data;
        const int cell = Inventory::kGrid + ses.hotbar.selected;
        const std::vector<InvSlot>& grid = ses.inventory.grid();
        if (cell >= 0 && cell < (int)grid.size() && !grid[cell].empty()) { item = grid[cell].id; data = grid[cell].data; }
        const int type = Foci_Find(item);
        const uint32_t book = Focus_BookId(data);
        auto program = [&](int slot) {
            return type >= 0 && slot >= 0 && slot < Foci_Types()[type].slots ? Focus_Program(Foci_Types()[type], book, slot) : std::string();
        };
        if (in.hit(Act::SpellPrev) || in.hit(Act::SpellNext)) {
            bool filled[6];
            for (int i = 0; i < 6; ++i) filled[i] = !program(i).empty();
            castSlot = MagicSight_CycleSlot(castSlot, in.hit(Act::SpellNext) ? 1 : -1, 6, filled);
        }
        const bool press = MagicSight_CastPress(in.hit(Act::Cast), in.down(Act::Cast), settings.holdToCast) || (Focus_CastsRmb() && MagicSight_CastPress(in.hit(Act::Secondary), in.down(Act::Secondary), settings.holdToCast));
        if (press) {
            if (type < 0) GameUI_Toast(kNoFocusLine); // (#3698) as the offline game says it
            else if (program(castSlot).empty()) GameUI_Toast(kEmptySlotLine);
            else {
                const int aimed = Animals_AimedIndex();
                const uint32_t seq = NetClient_Cast(c, book, castSlot, aimed >= 0 ? Animals_NetId(aimed) : 0);
                if (seq != 0) { gClientDeck.ask = { seq, castSlot, book, item }; } // (#3911)
            }
        }
        while (!c.castResults.empty()) {
            const MsgCastResult m = c.castResults.front();
            c.castResults.pop_front();
            ClientDeck_Feed(gClientDeck, m); // (#3911)
            switch ((NetCastOutcome)m.outcome) {
                case NetCastOutcome::WindupStarted: CastWindupSound(m.waitMs); break;
                case NetCastOutcome::Cast: SpellSounds_Release(gCastSoundKind); BurdenSymptoms_Shoo(); SpellFx_CastFlash(); QuestBook_Count("spell_cast"); QuestBook_Count("arcane_cast"); break;
                case NetCastOutcome::Fizzled: GameUI_Toast(kFizzledLine); BurdenSymptoms_Shoo(); break;
                case NetCastOutcome::NoMana:
                    GameUI_Toast((m.flags & kNetCastBurden) ? kNoManaBurdenLine : kNoManaLine);
                    break;
                case NetCastOutcome::Refused: {
                    const ClientAsk& ask = gClientDeck.ask;
                    const int sentType = ask.seq != 0 && m.seq == ask.seq ? Foci_Find(ask.item) : -1;
                    const std::string line = CastRefusalLine((DeckReason)m.reason, sentType,
                        sentType >= 0 ? Focus_Program(Foci_Types()[sentType], ask.book, ask.slot) : std::string(),
                        Tome_Team(ResearchTab_Team()), EnvFlag("RAYLIBGAME_MAGIC_ALL"));
                    if (!line.empty()) GameUI_Toast(line.c_str());
                    break;
                }
                case NetCastOutcome::Interrupted: GameUI_Toast(kInterruptedLine); break;
                case NetCastOutcome::Refunded:
                    if (m.reason == kNetRefundMiss) GameUI_Toast(TextFormat("Nothing was hit: %.1f mana returned.", m.refundTenths / 10.0f));
                    else if (m.reason == kNetRefundEnded) GameUI_Toast(TextFormat("The spell ended early: %.1f mana returned.", m.refundTenths / 10.0f));
                    break;
                default: break;
            }
            if (m.flags & kNetCastBacklash) GameUI_Toast("The spell backlashes!");
        }
    }

    void CastUpdate(Scene& world, float dt, const PlayerInput& in) {
        if (gNetRole == NetRole::Client) { ClientCastUpdate(in); return; } // a joined client casts through the server (#2597)
        if (!SpellHost_EnsureTables()) return;
        // Captures: RAYLIBGAME_MAGIC_CAST=<s> casts by itself every s seconds (health starts at 40 so a Heal shows).
        static const float autoEvery = getenv("RAYLIBGAME_MAGIC_CAST") ? (float)atof(getenv("RAYLIBGAME_MAGIC_CAST")) : 0.0f;
        static float autoLeft = autoEvery;
        static bool autoStarted = false;
        bool autoPress = false;
        if (autoEvery > 0.0f) {
            if (!autoStarted) { autoStarted = true; LocalSession().survival.health = 40.0f; }
            autoLeft -= dt;
            if (autoLeft <= 0.0f) { autoLeft = autoEvery; autoPress = true; }
        }
        // The spell keys: the next or previous filled slot of the held focus (ProgramOf is "" beyond its slots).
        if (in.hit(Act::SpellPrev) || in.hit(Act::SpellNext)) {
            bool filled[6];
            for (int i = 0; i < 6; ++i) filled[i] = !SpellHost_ProgramOf(&world, kSpellLocalCaster, i).empty();
            castSlot = MagicSight_CycleSlot(castSlot, in.hit(Act::SpellNext) ? 1 : -1, 6, filled);
        }
        const bool press = autoPress || MagicSight_CastPress(in.hit(Act::Cast), in.down(Act::Cast), settings.holdToCast) || (Focus_CastsRmb() && MagicSight_CastPress(in.hit(Act::Secondary), in.down(Act::Secondary), settings.holdToCast));
        if (press) {
            const int aimed = Animals_AimedIndex();
            const uint64_t hint = aimed >= 0 ? Animals_NetId(aimed) : 0;
            const SpellCastAnswer a = SpellHost_Request(world, SimTick(), kSpellLocalCaster, castSlot, hint);
            const InvSlot& held = LocalSession().inventory.grid()[Inventory::kGrid + LocalSession().hotbar.selected];
            const std::string line = CastRefusalLine(a.reason, Foci_Find(held.id), SpellHost_ProgramOf(&world, kSpellLocalCaster, castSlot),
                Tome_Team(ResearchTab_Team()), EnvFlag("RAYLIBGAME_MAGIC_ALL"));
            if (!line.empty()) GameUI_Toast(line.c_str());
            else CastWindupSound(a.windupMs);
        }
        // What the host reports: a reset starts the count again, so a lower last seq means start over.
        const std::vector<SpellHostEvent>& events = SpellHost_Events();
        if (events.empty() || events.back().seq < lastEventSeq) lastEventSeq = 0;
        for (const SpellHostEvent& e : events) {
            if (e.seq <= lastEventSeq || e.caster != kSpellLocalCaster) continue;
            if (e.refund) {
                if (e.reason == kRefundMiss) GameUI_Toast(TextFormat("Nothing was hit: %.1f mana returned.", e.refunded));
                else if (e.reason == kRefundEnded) GameUI_Toast(TextFormat("The spell ended early: %.1f mana returned.", e.refunded));
                continue;
            }
            switch (e.outcome) {
                case SpellCastOutcome::Cast: SpellSounds_Release(gCastSoundKind); BurdenSymptoms_Shoo(); SpellFx_CastFlash(); QuestBook_Count("spell_cast"); QuestBook_Count("arcane_cast"); break;
                case SpellCastOutcome::Fizzled: GameUI_Toast(kFizzledLine); BurdenSymptoms_Shoo(); break;
                case SpellCastOutcome::NoMana: GameUI_Toast(e.burdenOnly ? kNoManaBurdenLine : kNoManaLine); break;
                case SpellCastOutcome::Interrupted: GameUI_Toast(kInterruptedLine); break;
                case SpellCastOutcome::NoFocus: GameUI_Toast(kNoFocusLine); break;
            }
            if (e.backlash) GameUI_Toast("The spell backlashes!");
        }
        if (!events.empty()) lastEventSeq = events.back().seq;
    }

    // What the crosshair is on, within the sight's range: an animal, a node's glow, or rock.
    // `claim`: what a joined client sends the server for it (#5327).
    bool StudyTarget(Scene& world, const MagicPlayerState& s, std::string& type, std::string& name, MsgStudy& claim) {
        const float range = MagicSight_Range(s);
        const int a = Animals_AimedIndex();
        if (a >= 0) {
            const auto [id, display] = Animals_SpeciesOf(a);
            if (!id.empty()) { type = "creature:" + id; name = display.empty() ? id : display; claim = { 0, Animals_NetId(a), {} }; return true; }
        }
        ManaNode node; float d = 0.0f;
        if (Magic_SightNodeAhead(world, range, node, d) && node.kind >= 0) {
            type = "node:" + Mana_Kind(node.kind).id;
            name = Mana_Kind(node.kind).name + " node";
            claim = { 1, node.id, { node.dir.x, node.dir.y, node.dir.z } };
            return true;
        }
        Planetoid* body = nullptr; Vector3 local{}, normal{};
        if (TerrainTool_LastHit(body, local, normal) && body && body == StartPlanet(world)) {
            const auto* pf = dynamic_cast<const PlanetField*>(body->field.get());
            const Vector3 eye = body->toLocal(world.camera.position);
            if (pf && Vector3Distance(eye, local) <= range) {
                type = MagicSight_RockType(*pf, local);
                if (!type.empty()) {
                    claim = { 2, 0, { local.x, local.y, local.z } };
                    name = type.substr(5);
                    if (!name.empty()) name[0] = (char)toupper((unsigned char)name[0]);
                    return true;
                }
            }
        }
        return false;
    }
}

std::string MagicSight_RockType(const PlanetField& pf, Vector3 local) {
    const float r = Vector3Length(local);
    if (r <= 1.0f) return "";
    const char* rock = pf.stoneKind(Vector3Scale(local, (r - 0.5f) / r)); // just inside the face
    return rock && rock[0] ? std::string("rock:") + rock : std::string();
}

int MagicSight_CastSlot() { return castSlot; }
void MagicSight_SetCastSlot(int slot) { castSlot = std::clamp(slot, 0, 5); }

int MagicSight_CycleSlot(int slot, int dir, int slots, const bool* filled) {
    if (slots <= 0 || dir == 0 || !filled) return slot;
    const int step = dir > 0 ? 1 : -1;
    for (int k = 1; k <= slots; ++k) {
        const int i = ((slot + step * k) % slots + slots) % slots;
        if (filled[i]) return i;
    }
    return slot;
}

float MagicSight_Flow(const ManaField& f, Vector3 local) {
    float flow = 0.0f;
    if (Vector3Length(local) > 1.0f) for (int k = 0; k < kManaBases; ++k) flow = std::max(flow, f.lineFlow(k, Vector3Normalize(local)));
    return flow;
}

// (#2923) Does the cast key press count: the key went down this frame (`hit`), or, with hold-to-cast, it is still held (`down`).
bool MagicSight_CastPress(bool hit, bool down, bool holdToCast) { return hit || (holdToCast && down); }

void MagicSight_Update(Scene& world, float dt, const PlayerInput& in) {
    if (!Magic_Enabled()) return;
    MagicPlayerState& s = LocalSession().magic;
    Shrine_Update(world, dt);         // (#2402) the ward and the night cure
    Ritual_Update(world, dt); // (#1259)
    BurdenSymptoms_Update(world, dt); // (#2403) the wisp (after the ward: it pauses inside it)
    static const bool grant = EnvFlag("RAYLIBGAME_MAGIC_SIGHT"); // until discovery (#1250) teaches First Sight
    if (const int team = Teams_Of(PlayerId_Local())) Tome_ApplyEffects(Tome_Team(team), s); // (#1251) the team's pages: First Sight, range, through rock (no team yet: none)
    if (grant && MagicSight_Learn(s)) { // =show: and shown (captures)
        const char* e = getenv("RAYLIBGAME_MAGIC_SIGHT");
        if (e && strcmp(e, "show") == 0) MagicSight_SetShown(s, true);
        if (const char* t = getenv("RAYLIBGAME_MAGIC_SIGHT_TIER")) s.sightTier = std::clamp(atoi(t), 0, 2); // captures: 0-2 (50/150/400 m) before the attunement pages
    }
    // The pool refills, faster on a ley line.
    if (const ManaField* f = Magic_Field(world)) {
        float flow = 0.0f;
        if (Planetoid* p = StartPlanet(world); p && player.nearest == p) flow = MagicSight_Flow(*f, p->toLocalOf(player.position, world.renderOrigin));
        MagicSight_Regen(s, dt * Burden_RegenFactor(s.burden), flow); // (#1255) Unsettled and up: 10% slower
        Strain_Drain(s, dt, false);
        Forbidden_Tick(s.forbidden, dt); // (#3799) taint fades like strain: this player's, the server's state replaces a joined client's
    }
    // The key: a tap toggles the overlay, a hold studies what the crosshair is on (only while the sight is shown).
    const bool down = in.down(Act::MagicSight);
    if (down) {
        held += dt;
        if (held >= kSightTapSeconds && s.shown && !studiedThisHold) {
            std::string type, name;
            MsgStudy claim;
            if (StudyTarget(world, s, type, name, claim)) {
                if (type != target) { target = type; targetName = name; progress = 0.0f; }
                progress += dt;
                if (progress >= kStudySeconds) {
                    // (#5327) A joined client only asks: the server counts it, and its MagicState brings the result. The copy is for the toast.
                    const bool joined = gNetRole == NetRole::Client && gNetClient;
                    MagicPlayerState copy = joined ? s : MagicPlayerState{};
                    MagicPlayerState& to = joined ? copy : s;
                    const float v = MagicSight_Study(to, target);
                    if (joined) NetClient_Study(*gNetClient, claim);
                    else {
                        QuestBook_Count("arcane_study"); // (#1250) the Arcane line
                        QuestBook_AtLeast("arcane_kinds", MagicDiscovery_NodeKindsStudied(s));
                        ResearchInsight_Local(v * kInsightPerStudy); // (#3666) (a joined player's: Host_Study)
                    }
                    Tome_GrantStudy(to, target, v); // (#1251) its aspects
                    std::string gained;
                    if (const auto* asp = Aspects_Of(target))
                        for (const auto& [id, n] : *asp) { const AspectDef* a = Aspects_Find(id); gained += TextFormat("%s+%.1f %s", gained.empty() ? "" : ", ", v * n, a ? a->name.c_str() : id.c_str()); }
                    if (gained.empty()) gained = "nothing you can name yet";
                    GameUI_Toast(TextFormat(v >= 1.0f ? "Studied: %s (%s)" : "Studied: %s again, less to learn (%s)", targetName.c_str(), gained.c_str()));
                    studiedThisHold = true;
                    progress = 0.0f;
                }
            } else { target.clear(); progress = 0.0f; }
        }
    } else if (wasDown) {
        if (held < kSightTapSeconds) {
            if (!s.sight) GameUI_Toast("Nothing answers. (Magic sight is learned from the First Sight page.)");
            else if (MagicSight_SetShown(s, !s.shown) && s.shown) QuestBook_Count("arcane_sight"); // (#1250)
        }
        held = 0.0f; target.clear(); progress = 0.0f; studiedThisHold = false;
    }
    wasDown = down;
    CastUpdate(world, dt, in);
    // (#2770) The wind-up ring before the hand, from the same wind-up the HUD bar shows.
    float wind = 0.0f;
    const bool client = gNetRole == NetRole::Client && gNetClient;
    if (client ? CastGate_Winding(gNetClient->cast, GetTime(), wind) : SpellHost_Winding(kSpellLocalCaster, SimTick(), wind))
        SpellFx_WindUp(wind, WindGlyphs());
}

void MagicSight_Draw3D(Scene& world) {
    if (!Magic_Enabled()) return;
    const MagicPlayerState& s = LocalSession().magic;
    if (s.sight && s.shown) {
        Magic_DrawSight3D(world, MagicSight_Range(s), s.throughRock);
        MagicMachines_DrawStreams(world); // (#2772) mana flowing from a node into its siphons
        Shrine_DrawWards(world); // (#2776) wards show to magic sight only (GUESS, #2479)
    }
    BurdenSymptoms_Draw3D(world); // (#2403) the wisp
}

void MagicSight_DrawHUD(Scene& world) {
    (void)world;
    if (!Magic_Enabled()) return;
    const MagicPlayerState& s = LocalSession().magic;
    BurdenSymptoms_DrawHUD(); // (#2403) the edge shimmer, with or without the sight
    const float sc = GameUI_HudScale();
    const int W = GetScreenWidth(), H = GetScreenHeight();
    // The cast (#2596), with or without the sight: the wind-up fills under the crosshair, then the wait drains.
    {
        const int cw = (int)(140 * sc), cx = W / 2 - cw / 2, cy = H / 2 + (int)(24 * sc), ch = (int)(5 * sc);
        float f = 0.0f;
        const bool client = gNetRole == NetRole::Client && gNetClient; // (#2597) the bar is the gate's, the wait the server's word
        if (client ? CastGate_Winding(gNetClient->cast, GetTime(), f) : SpellHost_Winding(kSpellLocalCaster, SimTick(), f)) {
            DrawRectangle(cx, cy, cw, ch, Fade(BLACK, 0.5f));
            DrawRectangle(cx, cy, (int)(cw * std::clamp(f, 0.0f, 1.0f)), ch, Fade(RAYWHITE, 0.9f));
        } else if (client) {
            const double left = gNetClient->cast.readyAt - GetTime(); // wall-clock: the gate's time base
            if (left > 0.0) {
                const Color col = left <= 0.5 ? Color{ 170, 170, 170, 200 } : Color{ 110, 160, 255, 220 };
                DrawRectangle(cx, cy, cw, ch, Fade(BLACK, 0.5f));
                DrawRectangle(cx, cy, (int)(cw * std::clamp((float)left, 0.0f, 1.0f)), ch, col);
            }
        } else if (const FocusDeck* d = SpellHost_Deck(kSpellLocalCaster); d && d->readyTick > SimTick()) {
            // GUESS: the deck does not say which wait it is (a cast delay or a recharge); G (#2598) draws the real pips.
            const long long left = d->readyTick - SimTick();
            const float frac = std::clamp((float)left / 60.0f, 0.0f, 1.0f);
            const Color col = left <= 30 ? Color{ 170, 170, 170, 200 } : Color{ 110, 160, 255, 220 };
            DrawRectangle(cx, cy, cw, ch, Fade(BLACK, 0.5f));
            DrawRectangle(cx, cy, (int)(cw * frac), ch, col);
        }
    }
    // (#2598, spec 6.2) The held focus's spell on a parchment plate right of the pool bar: the slot's number, the icons of the
    // next step's carrier and effect, its name, and a pip per step (the next one filled). Drawn with or without the sight.
    {
        SpellHudLine line;
        bool known = false;
        if (HeldSpellLine(line, known)) {
            namespace S = SpellStyle;
            auto Col = [](uint32_t c, float a = 1.0f) { return Color{ (unsigned char)(c & 255), (unsigned char)((c >> 8) & 255), (unsigned char)((c >> 16) & 255), (unsigned char)((c >> 24) * a) }; };
            const float em = 14.0f * sc, pad = 0.5f * em, icon = S::kHudIcon * em;
            const size_t space = line.text.find(' ');
            const std::string num = line.text.substr(0, space), name = space == std::string::npos ? std::string() : line.text.substr(space + 1);
            const int fs = (int)em, numW = MeasureText(num.c_str(), fs), nameW = MeasureText(name.c_str(), fs);
            const int icons = (line.carrier >= 0) + (line.effect >= 0);
            const bool pips = line.steps > 1;
            const float pw = pad + numW + 0.4f * em + icons * (icon + 0.2f * em) + nameW + pad, ph = (pips ? 2.3f : 1.6f) * em;
            const float px = (float)(W / 2 + (int)(110 * sc)) + 8.0f * sc, py = (float)(H - (int)(132 * sc)) + 8.0f * sc - ph;
            const Rectangle plate{ px, py, pw, ph };
            DrawRectangleRounded(plate, 0.25f, 6, Col(S::kParch));
            DrawRectangleRoundedLinesEx(plate, 0.25f, 6, std::max(1.0f, sc), Col(S::kInkEdge));
            float x = px + pad;
            const float rowY = py + 0.3f * em;
            DrawText(num.c_str(), (int)x, (int)rowY, fs, Col(S::kInk));
            x += numW + 0.4f * em;
            const auto& tokens = SpellTokens_All();
            for (const int tok : { line.carrier, line.effect }) {
                if (tok < 0 || tok >= (int)tokens.size()) continue;
                SpellIcons_Draw(tokens[tok].id, Rectangle{ x, rowY, icon, icon }, Col(S::kInk));
                x += icon + 0.2f * em;
            }
            DrawText(name.c_str(), (int)x, (int)rowY, fs, Col(S::kInk, known ? 1.0f : S::kDimAlpha));
            if (pips) {
                const float r = S::kPipSize * em * 0.5f, step = (S::kPipSize + S::kPipGap) * em, pipY = py + ph - 0.45f * em;
                for (int i = 0; i < line.steps; ++i) {
                    const Vector2 c{ px + pad + r + step * i, pipY };
                    if (i == line.next) DrawCircleV(c, r, Col(S::kInk));
                    else DrawRing(c, std::max(0.5f, r - 1.5f), r, 0.0f, 360.0f, 16, Col(S::kInk));
                }
            }
        }
    }
    if (!s.sight) return;
    // The pool, with the part the sight holds back, above the hotbar.
    const int bw = (int)(220 * sc), bh = (int)(8 * sc), bx = W / 2 - bw / 2, by = H - (int)(132 * sc);
    DrawRectangle(bx, by, bw, bh, Fade(BLACK, 0.45f));
    // (#2597) On a joined client: less what its casts spent since the server's last MagicState (the state brings the real pool).
    const float pool = MagicSight_ShownPool(s.pool, gNetRole == NetRole::Client && gNetClient ? gNetClient->cast.pendingSpentTenths : 0);
    DrawRectangle(bx, by, (int)(bw * std::clamp(pool / s.poolMax, 0.0f, 1.0f)), bh, Color{ 200, 170, 255, 200 });
    const float reserved = MagicSight_Reserved(s) / s.poolMax;
    if (reserved > 0.0f) DrawRectangle(bx + (int)(bw * (1.0f - reserved)), by, (int)(bw * reserved), bh, Color{ 120, 90, 200, 220 });
    const char* label = TextFormat("Aether %.0f / %.0f%s%s", pool, s.poolMax, s.shown ? TextFormat("  (sight holds %.0f)", MagicSight_Reserved(s)) : "", s.burden >= 20.0f ? TextFormat("   %s", Burden_BandName(Burden_Band(s.burden))) : ""); // (#1255) the burden band beside the pool
    DrawText(label, bx, by - (int)(16 * sc), (int)(14 * sc), Fade(RAYWHITE, 0.85f));
    // Studying: a bar under the crosshair with what it is.
    if (!target.empty() && progress > 0.0f) {
        const int sw = (int)(140 * sc), sx = W / 2 - sw / 2, sy = H / 2 + (int)(36 * sc);
        DrawRectangle(sx, sy, sw, (int)(5 * sc), Fade(BLACK, 0.5f));
        DrawRectangle(sx, sy, (int)(sw * std::clamp(progress / kStudySeconds, 0.0f, 1.0f)), (int)(5 * sc), Color{ 200, 170, 255, 230 });
        DrawText(TextFormat("Studying %s", targetName.c_str()), sx, sy + (int)(8 * sc), (int)(14 * sc), Fade(RAYWHITE, 0.9f));
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1249): range, the pool's reserve, learning and showing, studies, the record's lines ----
#include <gtest/gtest.h>
#include <sstream>
#include "unit_helpers.h"

TEST(MagicSight, ShownOnlyWhenKnownAndHoldsTenPercent) {
    MagicPlayerState s;
    EXPECT_FALSE(MagicSight_SetShown(s, true)) << "not known yet";
    EXPECT_FALSE(s.shown);
    EXPECT_FLOAT_EQ(MagicSight_Reserved(s), 0.0f);
    EXPECT_TRUE(MagicSight_Learn(s));
    EXPECT_FALSE(MagicSight_Learn(s)) << "permanent: learned once";
    EXPECT_FLOAT_EQ(MagicSight_Reserved(s), 0.0f) << "free while hidden (decided)";
    EXPECT_TRUE(MagicSight_SetShown(s, true));
    EXPECT_FLOAT_EQ(MagicSight_Reserved(s), 10.0f) << "10% of the pool while shown";
    EXPECT_FLOAT_EQ(MagicSight_Available(s), 90.0f);
    s.pool = 5.0f;
    EXPECT_FLOAT_EQ(MagicSight_Available(s), 0.0f) << "never below zero";
    s.poolMax = 250.0f; s.pool = 250.0f;
    EXPECT_FLOAT_EQ(MagicSight_Reserved(s), 25.0f) << "a share of the pool, not a fixed amount";
}

TEST(MagicSight, RangeFollowsAttunement) {
    MagicPlayerState s;
    EXPECT_FLOAT_EQ(MagicSight_Range(s), 50.0f);
    s.sightTier = 1; EXPECT_FLOAT_EQ(MagicSight_Range(s), 150.0f);
    s.sightTier = 2; EXPECT_FLOAT_EQ(MagicSight_Range(s), 400.0f);
    s.sightTier = 9; EXPECT_FLOAT_EQ(MagicSight_Range(s), 400.0f);
}

TEST(MagicSight, StudyingGivesFullInsightTheFirstTimeAndLessAfter) {
    MagicPlayerState s;
    EXPECT_FLOAT_EQ(MagicSight_Study(s, "node:storm"), 1.0f);
    EXPECT_FLOAT_EQ(MagicSight_Study(s, "node:storm"), 0.5f);
    EXPECT_FLOAT_EQ(MagicSight_Study(s, "node:storm"), 0.25f);
    EXPECT_FLOAT_EQ(MagicSight_Study(s, "creature:deer"), 1.0f) << "per type";
    for (int i = 0; i < 10; ++i) MagicSight_Study(s, "node:storm");
    EXPECT_FLOAT_EQ(MagicSight_StudyValue(s, "node:storm"), 0.1f) << "never nothing";
}

TEST(MagicSight, ThePoolRefillsFasterOnLeyLines) {
    MagicPlayerState off, on;
    off.pool = on.pool = 0.0f;
    MagicSight_Regen(off, 10.0f, 0.0f);
    MagicSight_Regen(on, 10.0f, 1.0f);
    EXPECT_GT(off.pool, 0.0f);
    EXPECT_GT(on.pool, 3.0f * off.pool);
    MagicSight_Regen(on, 1e6f, 2.0f);
    EXPECT_FLOAT_EQ(on.pool, on.poolMax) << "capped";
}

TEST(MagicSight, TheRecordKeepsItThroughSaveAndLoad) {
    MagicPlayerState a;
    MagicSight_Learn(a);
    MagicSight_SetShown(a, true);
    a.sightTier = 1; a.throughRock = true; a.pool = 42.5f; a.poolMax = 120.0f;
    a.studied["node:storm"] = 3; a.studied["rock:granite"] = 1;
    MagicPlayerState b;
    std::istringstream in(MagicSight_SaveText(a));
    for (std::string line; std::getline(in, line);) EXPECT_TRUE(MagicSight_LoadLine(b, line.c_str())) << line;
    EXPECT_TRUE(b.sight); EXPECT_TRUE(b.shown); EXPECT_EQ(b.sightTier, 1); EXPECT_TRUE(b.throughRock);
    EXPECT_NEAR(b.pool, 42.5f, 1e-3f); EXPECT_NEAR(b.poolMax, 120.0f, 1e-3f);
    EXPECT_EQ(b.studied, a.studied);
    EXPECT_FALSE(MagicSight_LoadLine(b, "skill_xp mining 3"));
    MagicPlayerState c;
    EXPECT_TRUE(MagicSight_LoadLine(c, "magic_sight 0 1 0 0"));
    EXPECT_FALSE(c.shown) << "never shown without the sight";
}

TEST(MagicSight, TheRecordKeepsForbiddenTaint) { // (#3799)
    MagicPlayerState a;
    EXPECT_EQ(MagicSight_SaveText(a).find("magic_taint"), std::string::npos) << "no taint, no line";
    a.forbidden.taint = 37.5f;
    MagicPlayerState b;
    std::istringstream in(MagicSight_SaveText(a));
    for (std::string line; std::getline(in, line);) EXPECT_TRUE(MagicSight_LoadLine(b, line.c_str())) << line;
    EXPECT_NEAR(b.forbidden.taint, 37.5f, 1e-3f);
    MagicPlayerState old; // a record from before taint: its lines leave it at 0
    EXPECT_TRUE(MagicSight_LoadLine(old, "magic_pool 50.000 100.000"));
    EXPECT_FLOAT_EQ(old.forbidden.taint, 0.0f);
    EXPECT_TRUE(MagicSight_LoadLine(old, "magic_taint 900"));
    EXPECT_FLOAT_EQ(old.forbidden.taint, 100.0f);
}

TEST(MagicSight, UpdateFadesForbiddenTaint) { // (#3799)
    static const auto field = std::make_shared<PlanetField>(7u, 100.0f, false); // outlives the mana field built from it
    Scene& world = UnitTest::FieldOnlyScene();
    world.objects.clear();
    auto* body = new Planetoid("taint", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 100.0f);
    body->field = field;
    world.objects.push_back(std::unique_ptr<Object>(body));
    const auto nearest = player.nearest;
    player.nearest = nullptr;
    MagicPlayerState& s = LocalSession().magic;
    const MagicPlayerState before = s;
    s = MagicPlayerState{};
    s.forbidden.taint = 50.0f;
    MagicSight_Update(world, 18.0f, PlayerInput::None()); // a full bar fades in 1800 s
    EXPECT_NEAR(s.forbidden.taint, 49.0f, 1e-3f);
    s = before;
    player.nearest = nearest;
    world.objects.clear();
}

TEST(MagicSightCast, CycleSlotSkipsEmptySlotsAndWraps) {
    const bool filled[6] = { true, false, false, true, false, true };
    EXPECT_EQ(MagicSight_CycleSlot(3, 1, 6, filled), 5);
    EXPECT_EQ(MagicSight_CycleSlot(5, 1, 6, filled), 0);
    EXPECT_EQ(MagicSight_CycleSlot(0, -1, 6, filled), 5);
    EXPECT_EQ(MagicSight_CycleSlot(4, 1, 6, filled), 5);
    const bool none[6] = { false, false, false, false, false, false };
    EXPECT_EQ(MagicSight_CycleSlot(2, 1, 6, none), 2);
    EXPECT_EQ(MagicSight_CycleSlot(2, 1, 0, filled), 2) << "no slots";
    EXPECT_EQ(MagicSight_CycleSlot(2, 0, 6, filled), 2) << "no direction";
    const bool only3[6] = { false, false, false, true, false, false };
    EXPECT_EQ(MagicSight_CycleSlot(3, 1, 6, only3), 3);
    MagicSight_SetCastSlot(9);
    EXPECT_EQ(MagicSight_CastSlot(), 5);
    MagicSight_SetCastSlot(-2);
    EXPECT_EQ(MagicSight_CastSlot(), 0);
}

TEST(MagicSightCast, ClientDeckMirrorTracksTheHostDeck) {
    ClientDeck d;
    d.ask = { 7, 2, 42, "rod" };
    MsgCastResult m;
    m.seq = 8; m.outcome = (uint8_t)NetCastOutcome::WindupStarted;
    ClientDeck_Feed(d, m);
    EXPECT_FALSE(d.valid) << "untracked seq ignored";
    m.seq = 7; m.pos = 1;
    ClientDeck_Feed(d, m);
    EXPECT_TRUE(d.valid); EXPECT_EQ(d.pos, 1) << "WindupStarted names the wound-up step";
    EXPECT_TRUE(ClientDeck_Matches(d, 2, 42, "rod"));
    EXPECT_FALSE(ClientDeck_Matches(d, 3, 42, "rod"));
    EXPECT_FALSE(ClientDeck_Matches(d, 2, 43, "rod"));
    EXPECT_FALSE(ClientDeck_Matches(d, 2, 42, "wand"));
    m.outcome = (uint8_t)NetCastOutcome::Interrupted; m.pos = 9;
    ClientDeck_Feed(d, m);
    EXPECT_EQ(d.pos, 1) << "Interrupted leaves the deck";
    m.outcome = (uint8_t)NetCastOutcome::NoMana; m.pos = 9;
    ClientDeck_Feed(d, m);
    EXPECT_EQ(d.pos, 1) << "NoMana leaves the deck";
    m.outcome = (uint8_t)NetCastOutcome::Refused; m.reason = (uint8_t)DeckReason::Busy; m.pos = 9;
    ClientDeck_Feed(d, m);
    EXPECT_EQ(d.pos, 1) << "a refusal leaves the deck";
    m.outcome = (uint8_t)NetCastOutcome::Cast; m.pos = 1; m.steps = 3;
    ClientDeck_Feed(d, m);
    EXPECT_EQ(d.pos, 2); EXPECT_EQ(d.steps, 3);
    m.outcome = (uint8_t)NetCastOutcome::Cast; m.pos = 2; m.steps = 3;
    ClientDeck_Feed(d, m);
    EXPECT_EQ(d.pos, 0) << "wraps at steps";
    m.outcome = (uint8_t)NetCastOutcome::Fizzled; m.pos = 0; m.steps = 3;
    ClientDeck_Feed(d, m);
    EXPECT_EQ(d.pos, 1);
    m.outcome = (uint8_t)NetCastOutcome::Refunded; m.reason = (uint8_t)kNetRefundMiss;
    ClientDeck_Feed(d, m);
    EXPECT_EQ(d.pos, 1) << "a refund leaves the deck";
    // Another slot asked and refused: the host's deck stays, so the mirror does too, and the new slot shows no step.
    d.ask = { 9, 3, 42, "rod" };
    m.seq = 9; m.outcome = (uint8_t)NetCastOutcome::Refused; m.reason = (uint8_t)DeckReason::Busy; m.pos = 1;
    ClientDeck_Feed(d, m);
    EXPECT_FALSE(ClientDeck_Matches(d, 3, 42, "rod")) << "the other slot's step is not shown for this one";
    EXPECT_TRUE(ClientDeck_Matches(d, 2, 42, "rod")); EXPECT_EQ(d.pos, 1);
    // The accepted cast still advances while a later request is unanswered.
    m.seq = 7; m.outcome = (uint8_t)NetCastOutcome::Cast; m.pos = 1; m.steps = 3;
    ClientDeck_Feed(d, m);
    EXPECT_EQ(d.pos, 2);
    d.ask = { 10, 3, 42, "rod" };
    m.seq = 10; m.outcome = (uint8_t)NetCastOutcome::WindupStarted; m.pos = 0;
    ClientDeck_Feed(d, m);
    EXPECT_TRUE(ClientDeck_Matches(d, 3, 42, "rod")); EXPECT_EQ(d.pos, 0);
    EXPECT_FALSE(ClientDeck_Matches(d, 2, 42, "rod"));
    d.Reset();
    EXPECT_FALSE(d.valid); EXPECT_EQ(d.ask.seq, 0u); EXPECT_EQ(d.seq, 0u); EXPECT_EQ(d.pos, 0); EXPECT_EQ(d.slot, -1);
    EXPECT_FALSE(ClientDeck_Matches(d, 2, 42, "rod")) << "reset clears";
}

TEST(MagicSight, CastPressHoldsOnlyWhenAsked) {
    // (hit,down,hold) -> expected
    EXPECT_TRUE(MagicSight_CastPress(true, true, false));
    EXPECT_FALSE(MagicSight_CastPress(false, true, false));
    EXPECT_TRUE(MagicSight_CastPress(false, true, true));
    EXPECT_FALSE(MagicSight_CastPress(false, false, true));
    EXPECT_TRUE(MagicSight_CastPress(true, false, true));
}

TEST(MagicSight, EveryDeckRefusalHasNamedText) {
    const DeckReason rs[] = { DeckReason::Dead, DeckReason::NoFocus, DeckReason::EmptySlot, DeckReason::Busy, DeckReason::Invalid };
    const char* names[] = { "Dead", "NoFocus", "EmptySlot", "Busy", "Invalid" };
    for (int i = 0; i < 5; ++i) {
        const std::string s = DeckRefusalLine(rs[i]), p = std::string(names[i]) + ": ";
        EXPECT_EQ(s.compare(0, p.size(), p), 0) << s;
        EXPECT_GT(s.size(), p.size());
    }
    EXPECT_EQ(DeckRefusalLine(DeckReason::None), "");
}

TEST(MagicSight, AnInvalidSpellNamesItsCompileError) {
    ASSERT_TRUE(SpellHost_EnsureTables());
    ASSERT_TRUE(Tome_Load());
    SpellPlans_Clear();
    const TomeState none;
    const int wand = Foci_Find("wand");
    EXPECT_EQ(CastRefusalLine(DeckReason::Invalid, wand, "g1/rt,to/0.0-1", none, false), "NoEffect: Touch carries no effect.");
    EXPECT_EQ(CastRefusalLine(DeckReason::Invalid, wand, "g1/rt,to,ch/0.0-1,1.0-2", none, false), "Locked: Chill is not in your tome yet.");
    // Nothing to name (no program, or it compiles): the deck's own line; other reasons are unchanged.
    EXPECT_EQ(CastRefusalLine(DeckReason::Invalid, -1, "", none, false), DeckRefusalLine(DeckReason::Invalid));
    EXPECT_EQ(CastRefusalLine(DeckReason::Invalid, wand, "g1/rt,to,bu/0.0-1,1.0-2", none, false), DeckRefusalLine(DeckReason::Invalid));
    EXPECT_EQ(CastRefusalLine(DeckReason::Busy, wand, "g1/rt,to/0.0-1", none, false), DeckRefusalLine(DeckReason::Busy));
    SpellPlans_Clear();
}
#endif
