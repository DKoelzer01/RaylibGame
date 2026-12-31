// Grammar for constrained decoding: trade_reply_v1 is the 3-line trader text (act mood, say, deal), goal_lines_v1 the goal lines.
#include "llm/aigrammar.h"
#include "llm/aivalidate_plan.h"
#include <algorithm>
#include <map>
#include <set>
#include <string>
#include <vector>

namespace {
bool ValidItemId(const std::string& s) {
    if (s.empty()) return false;
    for (char c : s) {
        if (!((c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '_' || c == '-'))
            return false;
    }
    return true;
}

bool ValidInt(const AiJson& j) {
    return j.IsInt() && j.n >= 1 && j.n <= 999999999;
}

std::vector<std::string> UniqueStringArray(const AiJson& ctx, const char* key) {
    std::vector<std::string> result;
    const AiJson* arr = ctx.Get(key);
    if (!arr || arr->kind != AiJson::Arr) return result;
    std::set<std::string> seen;
    for (const AiJson& item : arr->arr) {
        if (item.kind != AiJson::Str) continue;
        if (!ValidItemId(item.s)) continue;
        if (seen.insert(item.s).second) result.push_back(item.s);
    }
    return result;
}

std::string GoalRangeText(long long lo, long long hi) {
    return "<" + std::to_string(lo) + "-" + std::to_string(hi) + ">";
}

std::string GoalRuleName(int n, int c, int i) {
    return "g" + std::to_string(n) + "_" + std::to_string(c) + "_" + std::to_string(i);
}

std::string GoalLiteralText(const std::string& text) {
    std::string result = "\"";
    for (char c : text) {
        if (c == '\n') result += "\\n";
        else if (c == '"') result += "\\\"";
        else if (c == '\\') result += "\\\\";
        else result += c;
    }
    result += "\"";
    return result;
}

std::string GoalRangeAlternatives(const std::vector<std::pair<long long, long long>>& ranges) {
    std::string result;
    for (const auto& range : ranges) {
        if (!result.empty()) result += " | ";
        result += GoalRangeText(range.first, range.second);
    }
    return result;
}

long long GoalCurrentWeight(const AiJson& ctx, const std::string& kind, const std::string& target) {
    const AiJson* current = ctx.Get("current");
    if (!current || current->kind != AiJson::Arr) return 0;
    for (const AiJson& item : current->arr) {
        if (item.kind != AiJson::Obj) continue;
        const AiJson* k = item.Get("kind");
        const AiJson* t = item.Get("target");
        const AiJson* w = item.Get("weight");
        if (!k || !t || !w) continue;
        if (k->kind != AiJson::Str || k->s != kind) continue;
        if (t->kind != AiJson::Str || t->s != target) continue;
        if (!w->IsInt()) continue;
        return static_cast<long long>(w->n);
    }
    return 0;
}

bool GoalWeightRange(long long cur, long long* lo, long long* hi) {
    *lo = std::max(0LL, cur - 30);
    *hi = std::min(100LL, cur + 30);
    return *lo <= *hi;
}

std::string GoalRuleBody(
    int n,
    int c,
    int i,
    const std::vector<std::string>& kinds,
    const std::vector<std::string>& targets,
    const AiJson& ctx) {
    std::vector<std::string> alts;
    alts.push_back("\"\"");
    std::string sep = n > 0 ? "\"\\n\" " : "";
    alts.push_back(sep + "\"say \" st");
    if (n < 3) {
        for (int j = i; j < static_cast<int>(kinds.size()); ++j) {
            for (const std::string& target : targets) {
                long long cur = GoalCurrentWeight(ctx, kinds[j], target);
                long long lo = 0, hi = 0;
                if (!GoalWeightRange(cur, &lo, &hi)) continue;
                std::vector<std::pair<long long, long long>> same;
                std::vector<std::pair<long long, long long>> changed;
                if (lo <= cur && cur <= hi) same.push_back({cur, cur});
                if (lo <= cur - 1) changed.push_back({lo, cur - 1});
                if (cur + 1 <= hi) changed.push_back({cur + 1, hi});

                const std::string prefix = "goal " + kinds[j] + " " + target + " ";
                if (!same.empty()) {
                    int c2 = c;
                    if (c2 <= 2) {
                        alts.push_back(sep + GoalLiteralText(prefix) + " (" + GoalRangeAlternatives(same) +
                                       ") \" \" days " + GoalRuleName(n + 1, c2, j + 1));
                    }
                }
                if (!changed.empty()) {
                    int c2 = c + 1;
                    if (c2 <= 2) {
                        alts.push_back(sep + GoalLiteralText(prefix) + " (" + GoalRangeAlternatives(changed) +
                                       ") \" \" days " + GoalRuleName(n + 1, c2, j + 1));
                    }
                }
            }
        }
    }

    std::string result;
    for (const std::string& alt : alts) {
        if (!result.empty()) result += " | ";
        result += alt;
    }
    return result;
}

void GoalCollectRefs(const std::string& body, std::set<std::string>* refs) {
    size_t pos = 0;
    while (pos < body.size()) {
        size_t g = body.find(" days g", pos);
        if (g == std::string::npos) break;
        g += 6;  // at the 'g' of the rule name (" days " is 6 bytes)
        size_t numEnd = g + 1;
        while (numEnd < body.size() && body[numEnd] >= '0' && body[numEnd] <= '9') ++numEnd;
        if (numEnd < body.size() && body[numEnd] == '_') {
            ++numEnd;
            while (numEnd < body.size() && body[numEnd] >= '0' && body[numEnd] <= '9') ++numEnd;
            if (numEnd < body.size() && body[numEnd] == '_') {
                ++numEnd;
                while (numEnd < body.size() && body[numEnd] >= '0' && body[numEnd] <= '9') ++numEnd;
                refs->insert(body.substr(g, numEnd - g));
            }
        }
        pos = numEnd;
    }
}

void GoalWalk(const std::string& name, const std::map<std::string, std::string>& bodies, std::set<std::string>* visited, std::vector<std::string>* order) {
    if (!visited->insert(name).second) return;
    order->push_back(name);
    auto it = bodies.find(name);
    if (it == bodies.end()) return;
    std::set<std::string> refs;
    GoalCollectRefs(it->second, &refs);
    for (const std::string& ref : refs) GoalWalk(ref, bodies, visited, order);
}

// The mood word and the speech line, shared by the trade reply and the talk reply (#3087).
const char* const kMoodSayRules =
    "\nmood ::= \"warm\"|\"flat\"|\"wry\"|\"stern\"|\"wary\"|\"glad\""
    "\nsay ::= clause (\"|\" clause (\"|\" clause)?)?"
    // A clause is 2..70 bytes: the first one a letter or an apostrophe, the rest letters, spaces and sentence punctuation.
    "\nclause ::= [A-Za-z'] [A-Za-z ,.;!?'" "\\x2d" "]{1,69}";

}  // namespace

// Mood line and speech line only (#3087, Trader_BuildTalk).
std::string AiGrammar_TalkText() { return std::string("root ::= mood \"\\n\" say \"\\n\"") + kMoodSayRules; }

bool AiGrammar_TradeText(const AiJson& ctx, std::string* text, std::string* err) {
    if (err) err->clear();
    if (!text) {
        if (err) *err = "null text pointer";
        return false;
    }

    // One kept entry per usable item: the id, the side, the stock and the price band the deal line may name.
    struct TradeEntry { std::string side, id; long long qty, lo, hi; };
    std::vector<TradeEntry> usable;
    const AiJson* items = ctx.Get("items");
    if (items && items->kind == AiJson::Arr) {
        for (const AiJson& entry : items->arr) {
            if (entry.kind != AiJson::Obj) continue;
            const AiJson* id = entry.Get("id");
            const AiJson* side = entry.Get("side");
            const AiJson* qty = entry.Get("qty");
            const AiJson* lo = entry.Get("lo");
            const AiJson* hi = entry.Get("hi");
            // The id is a bare item name: 2..32 chars, first lower-case letter, rest lower-case letters, digits or '_'.
            if (!id || id->kind != AiJson::Str) continue;
            if (id->s.size() < 2 || id->s.size() > 32) continue;
            if (id->s[0] < 'a' || id->s[0] > 'z') continue;
            bool bad = false;
            for (size_t k = 1; k < id->s.size(); ++k) {
                char c = id->s[k];
                if (!((c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '_')) { bad = true; break; }
            }
            if (bad) continue;
            if (!side || side->kind != AiJson::Str) continue;
            if (side->s != "sell" && side->s != "buy") continue;
            if (!qty || !ValidInt(*qty)) continue;
            if (!lo || !lo->IsInt() || lo->n < 1 || lo->n > 999999999) continue;
            if (!hi || !hi->IsInt() || hi->n < 1 || hi->n > 999999999) continue;
            if (lo->n > hi->n) continue;
            // The deal line caps the quantity at 999 and the price at 99999 copper; a band above that is out of reach.
            TradeEntry e;
            e.side = side->s;
            e.id = id->s;
            e.qty = std::min(static_cast<long long>(qty->n), 999LL);
            e.lo = static_cast<long long>(lo->n);
            e.hi = std::min(static_cast<long long>(hi->n), 99999LL);
            if (e.lo > e.hi) continue;
            usable.push_back(e);
        }
    }

    bool hasUsable = !usable.empty();

    // Build grammar text line by line, separated by "\n".
    std::string g;

    // root: the deal branch only when at least one entry is kept.
    if (hasUsable) {
        g += "root ::= nodeal | dealt";
    } else {
        g += "root ::= nodeal";
    }

    g += "\nnodeal ::= nact \" \" mood \"\\n\" say \"\\n-\\n\"";
    if (hasUsable) g += "\ndealt ::= dact \" \" mood \"\\n\" say \"\\n\" dealnn \"\\n\"";

    g += "\nnact ::= \"greet\"|\"refuse\"|\"inform\"|\"warn\"|\"ask\"|\"chat\"|\"deflect\"|\"end\"";
    if (hasUsable) g += "\ndact ::= \"offer\"|\"counter\"|\"accept\"";

    g += kMoodSayRules;

    if (hasUsable) {
        g += "\ndealnn ::=";
        for (size_t i = 0; i < usable.size(); ++i) {
            const TradeEntry& e = usable[i];
            if (i > 0) g += " | ";
            g += "( \"" + e.side + " " + e.id + " \" <1-" + std::to_string(e.qty) + "> \" \" <"
                 + std::to_string(e.lo) + "-" + std::to_string(e.hi) + "> )";
        }
    }

    *text = g;
    return true;
}

bool AiGrammar_GoalText(const AiJson& ctx, std::string* text, std::string* err) {
    if (err) err->clear();
    if (!text) {
        if (err) *err = "null text pointer";
        return false;
    }

    std::vector<std::string> kinds = UniqueStringArray(ctx, "kinds");
    std::vector<std::string> targets = UniqueStringArray(ctx, "targets");
    if (kinds.size() > 8) {
        if (err) *err = "too many kinds";
        return false;
    }
    if (targets.size() > 8) {
        if (err) *err = "too many targets";
        return false;
    }

    std::map<std::string, std::string> bodies;
    for (int n = 0; n <= 3; ++n) {
        for (int c = 0; c <= 2; ++c) {
            for (int i = 0; i <= static_cast<int>(kinds.size()); ++i) {
                std::string name = GoalRuleName(n, c, i);
                bodies[name] = GoalRuleBody(n, c, i, kinds, targets, ctx);
            }
        }
    }

    std::set<std::string> visited;
    std::vector<std::string> order;
    GoalWalk("g0_0_0", bodies, &visited, &order);

    std::string g;
    for (const std::string& name : order) {
        if (!g.empty()) g += "\n";
        g += name + " ::= " + bodies[name];
    }
    if (!g.empty()) g += "\n";
    g += "st ::= [ -~]{1,120}\ndays ::= <1-3650>\nroot ::= g0_0_0";
    *text = g;
    return true;
}

// layout_hints_building_v1 (#4124): plan-hints reply text; ctx vocabularies narrow the word/slot rules.
bool AiGrammar_PlanHintsText(const AiJson& ctx, std::string* text, std::string* err) {
    if (err) err->clear();
    if (!text) { if (err) *err = "null text pointer"; return false; }
    auto lits = [](const std::vector<std::string>& v) {
        std::string s;
        for (const std::string& w : v) { if (!s.empty()) s += " | "; s += GoalLiteralText(w); }
        return s;
    };
    // Only ids Ai_ParsePlanText accepts become literals (#5236).
    auto words = [&ctx](const char* key) {
        std::vector<std::string> v = UniqueStringArray(ctx, key);
        v.erase(std::remove_if(v.begin(), v.end(), [](const std::string& w) { return !Ai_PlanWordOk(w); }), v.end());
        return v;
    };
    std::string slotAlts;
    for (const std::string& s : UniqueStringArray(ctx, "slots")) {
        if (!Ai_PlanSlotOk("@" + s)) continue;
        if (!slotAlts.empty()) slotAlts += " | ";
        slotAlts += GoalLiteralText("@" + s);
    }
    std::vector<std::string> purposes = words("purposes"), sizes = words("sizes"), buildings = words("buildings");
    // v2 vocabularies: only words the parser's allowed list accepts become literals.
    auto v2 = [](const AiJson& ctx, const char* key, const char* field) {
        const std::vector<std::string>& allowed = Ai_PlanV2Allowed(field);
        std::vector<std::string> v;
        for (const std::string& w : UniqueStringArray(ctx, key)) {
            if (std::find(allowed.begin(), allowed.end(), w) != allowed.end()) v.push_back(w);
        }
        return v;
    };
    std::vector<std::string> roofs = v2(ctx, "roofs", "roof"), windows = v2(ctx, "windows", "windows"),
                             decor = v2(ctx, "decor", "decor");
    std::string g = "root ::= \"plan v1 building surface\\n\" \"intent \" purpose \"\\n\" tail0";
    g += "\nftext ::= [ -~]{1,60}\nword ::= [A-Za-z] [A-Za-z0-9_]{0,31}";
    g += "\npurpose ::= " + (purposes.empty() ? std::string("word") : lits(purposes));
    g += "\nsize ::= " + (sizes.empty() ? std::string("word") : lits(sizes));
    g += "\nera ::= \"A\" | \"B\" | \"C\"";
    g += "\nbuilding ::= " + (buildings.empty() ? std::string("word") : lits(buildings));
    if (!roofs.empty()) g += "\nroof ::= " + lits(roofs);
    if (!windows.empty()) g += "\nwindows ::= " + lits(windows);
    if (!decor.empty()) g += "\ndecor ::= " + lits(decor);
    g += "\nslot ::= " + (slotAlts.empty() ? std::string("\"@\" [a-z] [a-z0-9_]{0,30}") : slotAlts);
    // Kinds in fixed order; the tail number after each kind is its index + 1 (fact is last, via fact0).
    std::vector<std::string> kinds;
    kinds.push_back("\"size \" size \"\\n\" tail1");
    kinds.push_back("\"storeys \" <0-99> \"\\n\" tail" + std::to_string(kinds.size() + 1));
    kinds.push_back("\"era \" era \"\\n\" tail" + std::to_string(kinds.size() + 1));
    kinds.push_back("\"wear \" <0-9> \"\\n\" tail" + std::to_string(kinds.size() + 1));
    kinds.push_back("\"budget \" <0-99999> \"\\n\" tail" + std::to_string(kinds.size() + 1));
    kinds.push_back("\"building \" building \"\\n\" tail" + std::to_string(kinds.size() + 1));
    if (!roofs.empty()) kinds.push_back("\"roof \" roof \"\\n\" tail" + std::to_string(kinds.size() + 1));
    if (!windows.empty()) kinds.push_back("\"windows \" windows \"\\n\" tail" + std::to_string(kinds.size() + 1));
    if (!decor.empty()) kinds.push_back("\"decor \" decor \"\\n\" tail" + std::to_string(kinds.size() + 1));
    kinds.push_back("\"fact \" slot \" \" ftext \"\\n\" fact0");
    const int nkinds = static_cast<int>(kinds.size());
    for (int n = 0; n < nkinds; ++n) {
        g += "\ntail" + std::to_string(n) + " ::= \"\"";
        for (int k = n; k < nkinds; ++k) g += " | " + kinds[k];
    }
    const std::string f = "\"fact \" slot \" \" ftext \"\\n\" ";
    for (int n = 0; n < 3; ++n) g += "\nfact" + std::to_string(n) + " ::= \"\" | " + f + "fact" + std::to_string(n + 1);
    g += "\nfact3 ::= \"\"";
    *text = g;
    return true;
}

// Dispatch by grammar id: the builders above, else false ("unknown grammar <id>").
bool AiGrammar_Text(const AiSchema& s, const AiJson& ctx, std::string* text, std::string* err) {
    if (err) err->clear();
    if (s.grammar == "trade_reply_v1") return AiGrammar_TradeText(ctx, text, err);
    if (s.grammar == "goal_lines_v1") return AiGrammar_GoalText(ctx, text, err);
    if (s.grammar == "layout_hints_building_v1") return AiGrammar_PlanHintsText(ctx, text, err);
    if (err) *err = "unknown grammar " + s.grammar;
    return false;
}

// Text then compile, rule `root`; a compile failure names the grammar the text came from.
bool AiGrammar_Compile(const AiSchema& s, const AiJson& ctx, LlmGrammar* out, std::string* err) {
    std::string text;
    if (!AiGrammar_Text(s, ctx, &text, err)) return false;
    if (!Gram_CompileText(text, "root", out, err)) {
        if (err) *err = "grammar " + s.grammar + ": " + *err;
        return false;
    }
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <algorithm>
#include <set>
#include <string>
#include "llm/llm_gmask.h"
#include "llm/llm_sampler.h"
#include "llm/aischema.h"

namespace {

// The two fuzz contexts: the trader's table and the player's goal board.
const char kTradeCtx[] = R"({"items":[{"id":"egg","side":"sell","qty":32,"lo":99,"hi":134},{"id":"shears","side":"buy","qty":4,"lo":148,"hi":229}]})";
const char kGoalCtx[] = R"({"kinds":["stock_food","expand","avenge"],"targets":["Saltford","Dunpit","grain"],"current":[{"kind":"expand","target":"Dunpit","weight":40}]})";
const char kPlanCtx[] = R"({"purposes":["farm","mine"],"sizes":["small","big"],"buildings":["mill","well"],"slots":["pit","store"]})";

// One compiled schema plus the tokenizer and trie the mask needs.
struct Rig { LlmTokenizer t; GTrie trie; LlmGrammar g; AiJson ctx; };

// Load the schema, parse ctx, compile the grammar, build the fixture tokenizer (eos = first type-3 token) and trie.
bool Make(const char* schemaId, const char* ctxText, Rig* rig) {
    AiSchema s;
    std::string err;
    if (!AiSchema_Load(schemaId, &s, &err)) return false;
    if (!AiJson_Parse(ctxText, &rig->ctx, &err)) return false;
    if (!AiGrammar_Compile(s, rig->ctx, &rig->g, &err)) return false;
    std::vector<std::string> tokens, merges;
    std::vector<uint8_t> types;
    Tok_FixtureParts(&tokens, &merges, &types);
    int32_t eosId = -1;
    for (size_t i = 0; i < types.size(); ++i) {
        if (types[i] == 3) { eosId = static_cast<int32_t>(i); break; }
    }
    if (eosId < 0) return false;
    if (!Tok_FromParts(tokens, merges, types, "qwen2", -1, eosId, -1, &rig->t, &err)) return false;
    GMask_BuildTrie(rig->t, &rig->trie);
    return true;
}

// splitmix64-style hash of x (the finalizer mix from the sampler).
uint64_t FuzzHash(uint64_t x) {
    uint64_t z = x;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

// Sample a full reply: per-step logits are a hash of (seed, step, token id) scaled to [-3, 3); the mask keeps the
// match alive, eos ends the text. False when nothing is permitted or after 3000 steps.
bool Gen(const Rig& rig, uint64_t seed, float temperature, std::string* text) {
    text->clear();
    LlmSampler samp;
    samp.temperature = temperature;
    Samp_Seed(&samp, seed);
    std::vector<int> set;
    Gram_Start(rig.g, &set);
    for (int step = 0; step < 3000; ++step) {
        std::vector<uint8_t> allowed;
        GMask_Compute(rig.g, rig.trie, set, &allowed);
        std::vector<float> logits(static_cast<size_t>(rig.trie.vocab));
        for (int i = 0; i < rig.trie.vocab; ++i) {
            uint64_t x = seed * 7919 + static_cast<uint64_t>(step) * 131071 + static_cast<uint64_t>(i);
            double u = static_cast<double>(FuzzHash(x) >> 40) * (1.0 / 16777216.0);  // 24 bits in [0,1)
            logits[i] = static_cast<float>(u * 6.0 - 3.0);
        }
        int32_t id = Samp_Pick(&samp, logits.data(), rig.trie.vocab, allowed.data());
        if (id < 0) return false;
        if (id == rig.t.eos) return true;
        std::vector<int> next;
        if (!GMask_Advance(rig.g, rig.t, set, id, &next)) return false;
        *text += rig.t.raw[id];
        set.swap(next);
    }
    return false;
}

// Advance byte by byte through `prefix` (each byte via its single-byte token); false when any byte is rejected.
bool FeedBytes(const Rig& rig, const std::string& prefix, std::vector<int>* set) {
    Gram_Start(rig.g, set);
    std::vector<int> next;
    for (size_t i = 0; i < prefix.size(); ++i) {
        int32_t id = rig.t.byteId[static_cast<unsigned char>(prefix[i])];
        if (id < 0 || !GMask_Advance(rig.g, rig.t, *set, id, &next)) return false;
        set->swap(next);
    }
    return true;
}

// True when byteId[c] is among the tokens the mask allows from `set`.
bool ByteAllowed(const Rig& rig, const std::vector<int>& set, char c) {
    std::vector<uint8_t> allowed;
    GMask_Compute(rig.g, rig.trie, set, &allowed);
    int32_t id = rig.t.byteId[static_cast<unsigned char>(c)];
    return id >= 0 && allowed[id] != 0;
}

}  // namespace

TEST(AiGrammarTrade, MatchesValidTrade) {
    AiJson ctx;
    std::string err;
    ASSERT_TRUE(AiJson_Parse(R"({"items":[{"id":"egg","side":"sell","qty":32,"lo":99,"hi":134},{"id":"shears","side":"buy","qty":4,"lo":148,"hi":229}]})", &ctx, &err)) << err;

    std::string text;
    ASSERT_TRUE(AiGrammar_TradeText(ctx, &text, &err)) << err;

    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText(text, "root", &g, &err)) << err;

    EXPECT_TRUE(Gram_Matches(g, "offer warm\nTwo eggs, one silver twenty.\nsell egg 2 120\n"));
    EXPECT_TRUE(Gram_Matches(g, "chat warm\nTwo eggs, one silver twenty.\n-\n"));
    EXPECT_TRUE(Gram_Matches(g, "accept glad\nDone.|Fine.|Good.\nbuy shears 4 148\n"));
    EXPECT_TRUE(Gram_Matches(g, "counter wry\nHm.\nsell egg 32 134\n"));
}

TEST(AiGrammarTrade, RejectsInvalidTrade) {
    AiJson ctx;
    std::string err;
    ASSERT_TRUE(AiJson_Parse(R"({"items":[{"id":"egg","side":"sell","qty":32,"lo":99,"hi":134},{"id":"shears","side":"buy","qty":4,"lo":148,"hi":229}]})", &ctx, &err)) << err;

    std::string text;
    ASSERT_TRUE(AiGrammar_TradeText(ctx, &text, &err)) << err;

    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText(text, "root", &g, &err)) << err;

    // The egg band is 99..134 copper over 1..32 in stock.
    EXPECT_FALSE(Gram_Matches(g, "offer warm\nHm.\nsell egg 2 135\n"));
    EXPECT_FALSE(Gram_Matches(g, "offer warm\nHm.\nsell egg 33 120\n"));
    EXPECT_FALSE(Gram_Matches(g, "offer warm\nHm.\nsell dragon 2 120\n"));
    EXPECT_FALSE(Gram_Matches(g, "offer warm\nHm.\nbuy egg 2 120\n"));
    // "accept" is a deal act: it needs a deal line, and a deal line needs a deal act.
    EXPECT_FALSE(Gram_Matches(g, "accept warm\nHm.\n-\n"));
    EXPECT_FALSE(Gram_Matches(g, "offer warm\nHm.\n-\n"));
    EXPECT_FALSE(Gram_Matches(g, "chat warm\nHm.\nsell egg 2 120\n"));
    // The last line always ends with a newline.
    EXPECT_FALSE(Gram_Matches(g, "offer warm\nHm.\nsell egg 2 120"));
    EXPECT_FALSE(Gram_Matches(g, "chat warm\nHm.|Hm.|Hm.|Hm.\n-\n"));
    EXPECT_FALSE(Gram_Matches(g, "chat warm\n\n-\n"));
    EXPECT_FALSE(Gram_Matches(g, "chat warm\n" + std::string("A") + std::string(70, 'a') + "\n-\n"));
    EXPECT_FALSE(Gram_Matches(g, "chat warm\nTwo 5 eggs\n-\n"));
    EXPECT_FALSE(Gram_Matches(g, "offer warm\nHm.\nsell egg 0 120\n"));
    EXPECT_FALSE(Gram_Matches(g, "offer warm\nHm.\nsell egg 2 0\n"));
    EXPECT_FALSE(Gram_Matches(g, "Offer warm\nHm.\n-\n"));
}

// The grammar and the validator must agree on every reply: the same text passes both or fails both.
TEST(AiGrammarTrade, AgreesWithValidator) {
    AiJson ctx;
    std::string err;
    ASSERT_TRUE(AiJson_Parse(kTradeCtx, &ctx, &err)) << err;

    std::string text;
    ASSERT_TRUE(AiGrammar_TradeText(ctx, &text, &err)) << err;

    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText(text, "root", &g, &err)) << err;

    const struct { std::string text; bool ok; } cases[] = {
        {"offer warm\nTwo eggs, one silver twenty.\nsell egg 2 120\n", true},
        {"chat flat\nHm.\n-\n", true},
        {"counter stern\nNo.|Maybe, maybe not.|Fine!\nbuy shears 4 148\n", true},
        {"accept glad\nDone.\nsell egg 32 99\n", true},
        {"warn wary\nIt's all I have.\n-\n", true},
        {"offer warm\nHm.\nsell egg 2 135\n", false},      // 135 is over the egg band (99..134)
        {"offer warm\nHm.\nsell egg 33 120\n", false},     // 33 is over the stock (32)
        {"offer warm\nHm.\nsell dragon 2 120\n", false},   // dragon is not in the table
        {"offer warm\nHm.\nbuy egg 2 120\n", false},       // egg is a sell entry
        {"offer warm\nHm.\nsell egg 0 120\n", false},      // the quantity starts at 1
        {"offer warm\nHm.\nsell egg 1000 120\n", false},   // the quantity is at most 3 digits
        {"offer warm\nHm.\nsell egg 2 100000\n", false},   // the price is at most 5 digits
        {"offer warm\nHm.\n-\n", false},                   // a deal act needs a deal line
        {"chat flat\nHm.\nsell egg 2 120\n", false},       // a non-deal act needs "-"
        {"chat flat\nHm.\n-", false},                      // the last line always ends with a newline
        {"chat flat\nOne.|Two.|Three.|Four.\n-\n", false},  // at most 3 clauses
        {"chat flat\n\n-\n", false},                       // a clause is never empty
        {"chat flat\n" + std::string("A") + std::string(70, 'a') + "\n-\n", false},  // a clause is at most 70 bytes
        {"chat flat\nTwo eggs for 5.\n-\n", false},        // a clause carries no digits
        {"Chat flat\nHm.\n-\n", false},                    // the act is lower-case
        {"chat angry\nHm.\n-\n", false},                   // angry is not a mood
    };
    for (const auto& c : cases) {
        EXPECT_EQ(Gram_Matches(g, c.text), c.ok) << c.text;
        AiJson out;
        out.kind = AiJson::Str;
        out.s = c.text;
        std::string why;
        EXPECT_EQ(AiSchema_Validate("trade_reply_v1", out, ctx, &why), c.ok) << c.text << ": " << why;
    }
}

TEST(AiGrammarTrade, EmptyContext) {
    AiJson ctx;
    std::string err;
    ASSERT_TRUE(AiJson_Parse("{}", &ctx, &err)) << err;

    std::string text;
    ASSERT_TRUE(AiGrammar_TradeText(ctx, &text, &err)) << err;

    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText(text, "root", &g, &err)) << err;

    EXPECT_TRUE(Gram_Matches(g, "chat warm\nTwo eggs.\n-\n"));
    EXPECT_FALSE(Gram_Matches(g, "accept warm\nTwo eggs.\n-\n"));
    EXPECT_FALSE(Gram_Matches(g, "offer warm\nTwo eggs.\n-\n"));
    EXPECT_FALSE(Gram_Matches(g, "chat warm\nTwo eggs.\nsell egg 2 120\n"));
}
TEST(AiGrammarGoal, MatchesSpecifiedGoalLines) {
    AiJson ctx;
    std::string err;
    ASSERT_TRUE(AiJson_Parse(R"({"kinds":["stock_food","expand","avenge"],"targets":["Saltford","Dunpit","grain"],"current":[{"kind":"expand","target":"Dunpit","weight":40}]})", &ctx, &err)) << err;

    std::string text;
    ASSERT_TRUE(AiGrammar_GoalText(ctx, &text, &err)) << err;

    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText(text, "root", &g, &err)) << err;

    EXPECT_TRUE(Gram_Matches(g, ""));
    EXPECT_TRUE(Gram_Matches(g, "say Hold the line."));
    EXPECT_TRUE(Gram_Matches(g, "goal stock_food grain 30 10\ngoal expand Dunpit 60 5\nsay Hold the line."));
    EXPECT_TRUE(Gram_Matches(g, "goal expand Dunpit 70 5"));
    EXPECT_TRUE(Gram_Matches(g, "goal expand Dunpit 40 5"));
    EXPECT_FALSE(Gram_Matches(g, "goal expand Dunpit 71 5"));
    EXPECT_FALSE(Gram_Matches(g, "goal avenge Dunpit 10 10\ngoal expand Dunpit 40 5"));
    EXPECT_FALSE(Gram_Matches(g, "goal stock_food grain 5 5\ngoal expand Saltford 5 5\ngoal avenge Dunpit 5 5"));
    EXPECT_FALSE(Gram_Matches(g, "goal stock_food grain 5 5\ngoal expand Dunpit 5 5\ngoal avenge Dunpit 5 5\ngoal expand Saltford 5 5"));
    EXPECT_FALSE(Gram_Matches(g, "say a\nsay b"));
    EXPECT_FALSE(Gram_Matches(g, "goal conquer Dunpit 5 5"));
    EXPECT_FALSE(Gram_Matches(g, "goal expand Atlantis 5 5"));
    EXPECT_FALSE(Gram_Matches(g, "goal stock_food grain 5 0"));
    EXPECT_FALSE(Gram_Matches(g, "goal stock_food grain 5 3651"));
    EXPECT_FALSE(Gram_Matches(g, "goal stock_food grain 05 5"));
    EXPECT_FALSE(Gram_Matches(g, "say " + std::string(121, 'a')));
    EXPECT_FALSE(Gram_Matches(g, "say"));
    EXPECT_FALSE(Gram_Matches(g, "say \n"));
}

TEST(AiGrammarGoal, RejectsTooManyKinds) {
    AiJson ctx;
    std::string err;
    ASSERT_TRUE(AiJson_Parse(R"({"kinds":["k1","k2","k3","k4","k5","k6","k7","k8","k9"],"targets":["Saltford"]})", &ctx, &err)) << err;

    std::string text;
    EXPECT_FALSE(AiGrammar_GoalText(ctx, &text, &err));
    EXPECT_NE(err.find("too many"), std::string::npos) << err;
}

TEST(AiGrammarDispatch, CompilesKnownIds) {
    const char* const ids[] = {"trade_reply", "goal_lines", "layout_hints_building"};
    for (const char* id : ids) {
        AiSchema s;
        std::string err;
        ASSERT_TRUE(AiSchema_Load(id, &s, &err)) << id << ": " << err;
        AiJson ctx;
        ASSERT_TRUE(AiJson_Parse("{}", &ctx, &err)) << err;

        LlmGrammar g;
        ASSERT_TRUE(AiGrammar_Compile(s, ctx, &g, &err)) << id << ": " << err;
        // goal_lines' fallback is the empty string, so the grammar must accept it.
        if (s.id == "goal_lines") EXPECT_TRUE(Gram_Matches(g, "")) << id;
        // trade_reply's fallback is the 3-line text the grammar must accept.
        if (s.id == "trade_reply")
            EXPECT_TRUE(Gram_Matches(g, "deflect flat\nNot today, friend.\n-\n")) << id;
        if (s.id == "layout_hints_building")
            EXPECT_TRUE(Gram_Matches(g, "plan v1 building surface\nintent farm\n")) << id;
    }
}

TEST(AiGrammarDispatch, UnknownGrammarId) {
    AiSchema s;
    s.grammar = "nope";
    AiJson ctx;
    std::string err;
    ASSERT_TRUE(AiJson_Parse("{}", &ctx, &err)) << err;

    LlmGrammar g;
    EXPECT_FALSE(AiGrammar_Compile(s, ctx, &g, &err));
    EXPECT_NE(err.find("unknown grammar"), std::string::npos) << err;
}

TEST(AiGrammarFuzz, TradeValid) {
    Rig rig;
    ASSERT_TRUE(Make("trade_reply", kTradeCtx, &rig));
    for (uint64_t seed = 1; seed <= 200; ++seed) {
        std::string text;
        ASSERT_TRUE(Gen(rig, seed, 1.0f, &text)) << "seed " << seed;
        // The text is the reply: 3 lines, the last one closed by its newline.
        ASSERT_FALSE(text.empty()) << "seed " << seed;
        ASSERT_EQ(text.back(), '\n') << "seed " << seed << " text: " << text;
        ASSERT_EQ(std::count(text.begin(), text.end(), '\n'), 3) << "seed " << seed << " text: " << text;
        AiJson out;
        out.kind = AiJson::Str;
        out.s = text;
        std::string reason;
        ASSERT_TRUE(AiSchema_Validate("trade_reply_v1", out, rig.ctx, &reason))
            << "seed " << seed << ": " << reason << " text: " << text;
    }
}

TEST(AiGrammarFuzz, GoalValid) {
    Rig rig;
    ASSERT_TRUE(Make("goal_lines", kGoalCtx, &rig));
    for (uint64_t seed = 1; seed <= 200; ++seed) {
        std::string text;
        ASSERT_TRUE(Gen(rig, seed, 1.0f, &text)) << "seed " << seed;
        AiJson out;
        out.kind = AiJson::Str;
        out.s = text;
        std::string reason;
        ASSERT_TRUE(AiSchema_Validate("goal_lines_v1", out, rig.ctx, &reason))
            << "seed " << seed << ": " << reason << " text: " << text;
    }
}

TEST(AiGrammarFuzz, PlanValid) {
    // With the ctx vocabularies, and with an empty ctx (free words and slot names).
    for (const char* ctxText : {kPlanCtx, "{}"}) {
        Rig rig;
        ASSERT_TRUE(Make("layout_hints_building", ctxText, &rig));
        int withFact = 0;
        for (uint64_t seed = 1; seed <= 200; ++seed) {
            std::string text;
            ASSERT_TRUE(Gen(rig, seed, 1.0f, &text)) << "seed " << seed << " ctx " << ctxText;
            AiJson out;
            out.kind = AiJson::Str;
            out.s = text;
            std::string reason;
            ASSERT_TRUE(AiSchema_Validate("layout_hints_building_v1", out, rig.ctx, &reason))
                << "seed " << seed << ": " << reason << " text: " << text;
            if (text.find("\nfact ") != std::string::npos) ++withFact;
        }
        // The samples must reach the optional lines, not only the header and intent.
        EXPECT_GT(withFact, 0) << ctxText;
    }
}

TEST(AiGrammarFuzz, PlanV2Valid) {
    Rig rig;
    ASSERT_TRUE(Make("layout_hints_building",
                     R"({"purposes":["farm","mine"],"sizes":["small","big"],"buildings":["mill","well"],"slots":["pit","store"],"roofs":["gable","hip"],"windows":["low","high"],"decor":["low","med"]})",
                     &rig));
    int withRoof = 0, withWindows = 0, withDecor = 0;
    for (uint64_t seed = 1; seed <= 200; ++seed) {
        std::string text;
        ASSERT_TRUE(Gen(rig, seed, 1.0f, &text)) << "seed " << seed;
        AiJson out;
        out.kind = AiJson::Str;
        out.s = text;
        std::string reason;
        ASSERT_TRUE(AiSchema_Validate("layout_hints_building_v1", out, rig.ctx, &reason))
            << "seed " << seed << ": " << reason << " text: " << text;
        if (text.find("\nroof ") != std::string::npos) ++withRoof;
        if (text.find("\nwindows ") != std::string::npos) ++withWindows;
        if (text.find("\ndecor ") != std::string::npos) ++withDecor;
    }
    // The samples must reach the v2 optional lines, not only the earlier lines.
    EXPECT_GT(withRoof, 0);
    EXPECT_GT(withWindows, 0);
    EXPECT_GT(withDecor, 0);
    PlanHints hints;
    std::string reason;
    ASSERT_TRUE(Ai_ParsePlanText("plan v1 building surface\nintent farm\n", &hints, &reason)) << reason;
    ASSERT_TRUE(Ai_ParsePlanText("plan v1 building surface\nintent farm\nbuilding mill\nroof gable\n", &hints, &reason)) << reason;
}

TEST(AiGrammarPlanHints, V2FieldsOfferedAndParse) {
    AiJson ctx;
    std::string err;
    ASSERT_TRUE(AiJson_Parse(R"({"roofs":["gable","round"],"windows":["low","high"],"decor":["med"]})", &ctx, &err)) << err;
    std::string text;
    ASSERT_TRUE(AiGrammar_PlanHintsText(ctx, &text, &err)) << err;
    EXPECT_NE(text.find("\"roof \" roof"), std::string::npos);
    EXPECT_NE(text.find("\"windows \" windows"), std::string::npos);
    EXPECT_NE(text.find("\"decor \" decor"), std::string::npos);
    EXPECT_NE(text.find("gable"), std::string::npos);
    EXPECT_NE(text.find("low"), std::string::npos);
    EXPECT_NE(text.find("med"), std::string::npos);
    EXPECT_EQ(text.find("round"), std::string::npos);  // not in Ai_PlanV2Allowed("roof")
    PlanHints hints;
    std::string reason;
    ASSERT_TRUE(Ai_ParsePlanText("plan v1 building surface\nintent farm\nbuilding mill\nroof gable\nwindows high\ndecor med\n", &hints, &reason)) << reason;
    EXPECT_EQ(hints.roof, "gable");
    EXPECT_EQ(hints.windows, "high");
    EXPECT_EQ(hints.decor, "med");
}

TEST(AiGrammarPlanHints, AbsentListsByteIdentical) {
    AiJson emptyCtx, emptyLists;
    std::string err;
    ASSERT_TRUE(AiJson_Parse("{}", &emptyCtx, &err)) << err;
    ASSERT_TRUE(AiJson_Parse(R"({"roofs":[],"windows":[],"decor":[]})", &emptyLists, &err)) << err;
    std::string a, b;
    ASSERT_TRUE(AiGrammar_PlanHintsText(emptyCtx, &a, &err)) << err;
    ASSERT_TRUE(AiGrammar_PlanHintsText(emptyLists, &b, &err)) << err;
    EXPECT_EQ(a, b);
    EXPECT_EQ(a.find("roof "), std::string::npos);
}

TEST(AiGrammarPlanHints, AbsentListsPinnedLiteral) {
    AiJson ctx;
    std::string err;
    ASSERT_TRUE(AiJson_Parse(R"({"purposes":["farm","mine"],"sizes":["small","big"],"buildings":["mill","well"],"slots":["pit","store"]})", &ctx, &err)) << err;
    std::string text;
    ASSERT_TRUE(AiGrammar_PlanHintsText(ctx, &text, &err)) << err;
    EXPECT_EQ(text, R"grammar(root ::= "plan v1 building surface\n" "intent " purpose "\n" tail0
ftext ::= [ -~]{1,60}
word ::= [A-Za-z] [A-Za-z0-9_]{0,31}
purpose ::= "farm" | "mine"
size ::= "small" | "big"
era ::= "A" | "B" | "C"
building ::= "mill" | "well"
slot ::= "@pit" | "@store"
tail0 ::= "" | "size " size "\n" tail1 | "storeys " <0-99> "\n" tail2 | "era " era "\n" tail3 | "wear " <0-9> "\n" tail4 | "budget " <0-99999> "\n" tail5 | "building " building "\n" tail6 | "fact " slot " " ftext "\n" fact0
tail1 ::= "" | "storeys " <0-99> "\n" tail2 | "era " era "\n" tail3 | "wear " <0-9> "\n" tail4 | "budget " <0-99999> "\n" tail5 | "building " building "\n" tail6 | "fact " slot " " ftext "\n" fact0
tail2 ::= "" | "era " era "\n" tail3 | "wear " <0-9> "\n" tail4 | "budget " <0-99999> "\n" tail5 | "building " building "\n" tail6 | "fact " slot " " ftext "\n" fact0
tail3 ::= "" | "wear " <0-9> "\n" tail4 | "budget " <0-99999> "\n" tail5 | "building " building "\n" tail6 | "fact " slot " " ftext "\n" fact0
tail4 ::= "" | "budget " <0-99999> "\n" tail5 | "building " building "\n" tail6 | "fact " slot " " ftext "\n" fact0
tail5 ::= "" | "building " building "\n" tail6 | "fact " slot " " ftext "\n" fact0
tail6 ::= "" | "fact " slot " " ftext "\n" fact0
fact0 ::= "" | "fact " slot " " ftext "\n" fact1
fact1 ::= "" | "fact " slot " " ftext "\n" fact2
fact2 ::= "" | "fact " slot " " ftext "\n" fact3
fact3 ::= "")grammar");
}

TEST(AiGrammarFuzz, Determinism) {
    Rig trade, goal;
    ASSERT_TRUE(Make("trade_reply", kTradeCtx, &trade));
    ASSERT_TRUE(Make("goal_lines", kGoalCtx, &goal));
    // Same seed twice: identical text for both schemas.
    for (uint64_t seed = 1; seed <= 200; ++seed) {
        std::string a, b;
        ASSERT_TRUE(Gen(trade, seed, 1.0f, &a)) << "seed " << seed;
        ASSERT_TRUE(Gen(trade, seed, 1.0f, &b)) << "seed " << seed;
        EXPECT_EQ(a, b) << "seed " << seed;
        std::string c, d;
        ASSERT_TRUE(Gen(goal, seed, 1.0f, &c)) << "seed " << seed;
        ASSERT_TRUE(Gen(goal, seed, 1.0f, &d)) << "seed " << seed;
        EXPECT_EQ(c, d) << "seed " << seed;
    }
    // Over seeds 1..50 the sampled trade replies must not collapse to one text.
    std::set<std::string> distinct;
    for (uint64_t seed = 1; seed <= 50; ++seed) {
        std::string text;
        ASSERT_TRUE(Gen(trade, seed, 1.0f, &text)) << "seed " << seed;
        distinct.insert(text);
    }
    EXPECT_GT(distinct.size(), 10u);
    // Temperature 0: valid, and identical on repeat.
    for (uint64_t seed = 1; seed <= 50; ++seed) {
        std::string text;
        ASSERT_TRUE(Gen(trade, seed, 0.0f, &text)) << "seed " << seed;
        AiJson out;
        out.kind = AiJson::Str;
        out.s = text;
        std::string reason;
        ASSERT_TRUE(AiSchema_Validate("trade_reply_v1", out, trade.ctx, &reason))
            << "seed " << seed << ": " << reason << " text: " << text;
        std::string again;
        ASSERT_TRUE(Gen(trade, seed, 0.0f, &again)) << "seed " << seed;
        EXPECT_EQ(text, again) << "seed " << seed;
    }
}

TEST(AiGrammarFuzz, HeaderFirst) {
    Rig rig;
    ASSERT_TRUE(Make("trade_reply", kTradeCtx, &rig));
    std::vector<int> set;
    ASSERT_TRUE(FeedBytes(rig, "offer warm", &set));
    // After the mood the only single-byte token allowed is the '\n' that closes the header line.
    for (int c = 0; c < 256; ++c) {
        bool allowed = ByteAllowed(rig, set, static_cast<char>(c));
        if (c == '\n') EXPECT_TRUE(allowed) << "byte " << c;
        else EXPECT_FALSE(allowed) << "byte " << c;
    }
    // After the '\n' the clause starts: letters and the apostrophe only.
    std::vector<int> next;
    ASSERT_TRUE(GMask_Advance(rig.g, rig.t, set, rig.t.byteId['\n'], &next));
    for (int c = 0; c < 256; ++c) {
        bool allowed = ByteAllowed(rig, next, static_cast<char>(c));
        bool letter = (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == '\'';
        EXPECT_EQ(allowed, letter) << "byte " << c;
    }
}

TEST(AiGrammarFuzz, RejectsInvalid) {
    Rig rig;
    ASSERT_TRUE(Make("trade_reply", kTradeCtx, &rig));
    // A price of 135 is over the egg band (99..134): after "...sell egg 2 13" the digits 0-4 keep a deal alive, '5' does not.
    std::vector<int> set;
    ASSERT_TRUE((FeedBytes(rig, "offer warm\nhi\nsell egg 2 13", &set)));
    EXPECT_FALSE(ByteAllowed(rig, set, '5'));
    EXPECT_TRUE(ByteAllowed(rig, set, '4'));
    EXPECT_FALSE(ByteAllowed(rig, set, '\n'));   // 13 alone is under the band (99..134)
    // After side "sell" only the sell entry (egg) fits: 'e' continues it, 's' (shears is a buy entry) and 'a' do not.
    ASSERT_TRUE((FeedBytes(rig, "offer warm\nhi\nsell ", &set)));
    EXPECT_FALSE(ByteAllowed(rig, set, 'a'));
    EXPECT_TRUE(ByteAllowed(rig, set, 'e'));
    EXPECT_FALSE(ByteAllowed(rig, set, 's'));
}

TEST(AiGrammarPlan, MatchesValid) {
    AiJson ctx;
    std::string err;
    ASSERT_TRUE(AiJson_Parse(R"({"purposes":["farm","mine"],"sizes":["small","big"],"buildings":["mill","well"],"slots":["pit","store"]})", &ctx, &err)) << err;
    std::string text;
    ASSERT_TRUE(AiGrammar_PlanHintsText(ctx, &text, &err)) << err;
    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText(text, "root", &g, &err)) << err;
    EXPECT_TRUE(Gram_Matches(g, "plan v1 building surface\nintent farm\n"));
    EXPECT_TRUE(Gram_Matches(g, "plan v1 building surface\nintent mine\nsize big\nera C\nwear 9\nbudget 99999\nbuilding well\nfact @pit dig here\nfact @store near\n"));
    EXPECT_TRUE(Gram_Matches(g, "plan v1 building surface\nintent farm\nfact @pit a\nfact @store b\nfact @pit c\nfact @store d\n"));
    EXPECT_FALSE(Gram_Matches(g, "plan v1 building surface\nintent dragon\n"));
    EXPECT_FALSE(Gram_Matches(g, "plan v1 building surface\nintent farm\nstoreys 100\n"));
    EXPECT_FALSE(Gram_Matches(g, "plan v1 building surface\nintent farm\nfact @pit a\nfact @store b\nfact @pit c\nfact @store d\nfact @pit e\n"));
    EXPECT_FALSE(Gram_Matches(g, "plan v1 building surface\nintent farm"));
}

// #5236: ids Ai_ParsePlanText rejects are not offered by the grammar.
TEST(AiGrammarPlan, SkipsIdsTheParserRejects) {
    const std::string tooLong(33, 'a');
    const std::string words = R"(["farm","dry-dock","9mill","_hut",")" + tooLong + R"("])";
    AiJson ctx;
    std::string err;
    ASSERT_TRUE(AiJson_Parse(R"({"purposes":)" + words + R"(,"sizes":)" + words + R"(,"buildings":)" + words +
                             R"(,"slots":["pit","Store","9a","a-b",")" + std::string(32, 'a') + R"("]})", &ctx, &err)) << err;
    std::string text;
    ASSERT_TRUE(AiGrammar_PlanHintsText(ctx, &text, &err)) << err;
    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText(text, "root", &g, &err)) << err;
    const std::string head = "plan v1 building surface\nintent farm\n";
    EXPECT_TRUE(Gram_Matches(g, head + "size farm\nbuilding farm\nfact @pit a\n"));
    for (const std::string& bad : {std::string("dry-dock"), std::string("9mill"), std::string("_hut"), tooLong}) {
        EXPECT_FALSE(Gram_Matches(g, "plan v1 building surface\nintent " + bad + "\n")) << bad;
        EXPECT_FALSE(Gram_Matches(g, head + "size " + bad + "\n")) << bad;
        EXPECT_FALSE(Gram_Matches(g, head + "building " + bad + "\n")) << bad;
    }
    for (const std::string& bad : {std::string("Store"), std::string("9a"), std::string("a-b"), std::string(32, 'a')})
        EXPECT_FALSE(Gram_Matches(g, head + "fact @" + bad + " x\n")) << bad;
}
#endif  // RAYLIBGAME_UNIT_TESTS
