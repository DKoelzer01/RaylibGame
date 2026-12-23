#include "trader_price.h"
#include <algorithm>
#include <cctype>
#include <set>
#include <vector>
#include <raylib.h>

namespace {
using Words = std::vector<std::string>;
TraderPriceStats gStats;

const char* const kUnits[20] = {"zero", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten",
    "eleven", "twelve", "thirteen", "fourteen", "fifteen", "sixteen", "seventeen", "eighteen", "nineteen"};
const char* const kTens[10] = {"", "", "twenty", "thirty", "forty", "fifty", "sixty", "seventy", "eighty", "ninety"};

// Lowercase letter and digit runs, and each of .,;!? as a word of its own, so "for fifty, fresh eggs" does not count
// eggs. Everything else separates (so "thirty-eight" is two words).
Words Split(const std::string& s) {
    Words w(1);
    for (const char c : s) {
        const bool stop = c == '.' || c == ',' || c == ';' || c == '!' || c == '?';
        if (std::isalnum((unsigned char)c)) { w.back() += (char)std::tolower((unsigned char)c); continue; }
        if (!w.back().empty()) w.emplace_back();
        if (stop) { w.back() = c; w.emplace_back(); }
    }
    if (w.back().empty()) w.pop_back();
    return w;
}
const std::string& At(const Words& w, size_t i) {
    static const std::string none;
    return i < w.size() ? w[i] : none;
}

int Unit(const std::string& w) { for (int i = 0; i < 20; ++i) if (w == kUnits[i]) return i; return -1; }
int Tens(const std::string& w) { for (int i = 2; i < 10; ++i) if (w == kTens[i]) return i * 10; return -1; }
int64_t Coin(const std::string& w) {
    if (w == "copper" || w == "coppers" || w == "coin" || w == "coins") return 1;
    if (w == "silver" || w == "silvers") return 100;
    if (w == "gold") return 10000;
    if (w == "platinum") return 1000000;
    return 0;
}
// "copper ore", "gold ring": the metal, not money.
bool MetalWord(const Words& w, size_t i) {
    static const std::set<std::string> things = {"ore", "ingot", "ingots", "bar", "bars", "wire", "pipe", "pipes", "vein",
        "veins", "ring", "rings", "nugget", "nuggets", "pick", "pickaxe", "sword", "axe", "tool", "tools"};
    return Coin(At(w, i)) > 0 && things.count(At(w, i + 1)) > 0;
}
bool ItemWord(const TraderRecord& trader, const std::string& w) {
    for (const TraderStockEntry& e : trader.stock) {
        const Words name = Split(e.item);
        if (!name.empty() && (w == name.back() || w == name.back() + "s" || w + "s" == name.back())) return true;
        if (name.size() > 1 && w == name.front()) return true;
    }
    return false;
}

// A number starting at w[i]; *end is the word after it. -1 when none starts there.
int64_t Number(const Words& w, size_t i, size_t* end) {
    int64_t total = 0, part = 0;
    size_t k = i;
    bool any = false;
    if ((At(w, k) == "a" || At(w, k) == "an") &&
        (At(w, k + 1) == "hundred" || At(w, k + 1) == "thousand" || At(w, k + 1) == "dozen" || Coin(At(w, k + 1)))) {
        part = 1; any = true; ++k;
    }
    for (;; ++k) {
        const std::string& s = At(w, k);
        if (!any && Unit(s) >= 0) part = Unit(s);
        else if (!any && Tens(s) >= 0) part = Tens(s);
        else if (any && Unit(s) > 0 && Unit(s) < 10 && part % 100 >= 20 && part % 10 == 0) part += Unit(s);
        else if (any && (Unit(s) > 0 || Tens(s) > 0) && part > 0 && part % 100 == 0) part += Unit(s) > 0 ? Unit(s) : Tens(s);
        else if (any && s == "and" && part % 100 == 0 && part > 0 && (Unit(At(w, k + 1)) > 0 || Tens(At(w, k + 1)) > 0)) continue;
        else if (s == "hundred" && any) part *= 100;
        else if (s == "thousand" && any) { total += part * 1000; part = 0; }
        else if (s == "dozen") part = (any ? part : 1) * 12;
        else break;
        any = true;
    }
    *end = k;
    return any ? total + part : -1;
}

// True when the number w[i, end) counts things rather than money. *items: it counts goods.
bool Counts(const TraderRecord& trader, const Words& w, size_t i, size_t end, bool* items) {
    static const std::set<std::string> things = {"day", "days", "year", "years", "hour", "hours", "week", "weeks",
        "month", "months", "season", "seasons", "winter", "winters", "summers", "mile", "miles", "time", "times", "moment",
        "moments", "thing", "things", "men", "folk", "people", "bandits", "caravans", "villages", "towns", "left"};
    size_t k = end;
    while (At(w, k) == "more" || At(w, k) == "fresh" || At(w, k) == "good" || At(w, k) == "fine" || At(w, k) == "new") ++k;
    *items = At(w, k) == "pair" || At(w, k) == "pairs" || ItemWord(trader, At(w, k)) || MetalWord(w, k);
    if (*items || things.count(At(w, k))) return true;
    static const std::set<std::string> ofWhat = {"them", "these", "those"};  // "two of them"
    if (At(w, k) == "of" && (ofWhat.count(At(w, k + 1)) || (end == i + 1 && w[i] == "one"))) return true;
    if (end != i + 1 || w[i] != "one") return false;
    // "one" as a word, not an amount: "that one", "no one", "one moment".
    static const std::set<std::string> before = {"no", "that", "this", "the", "which", "another", "good", "every", "any",
        "some", "each", "last", "next", "other", "new", "fine"};
    static const std::set<std::string> after = {"more", "thing", "day", "who", "way"};
    return (i > 0 && before.count(w[i - 1])) || after.count(At(w, i + 1));
}

// The single rule price of the items `words` name; 0 when none, or when they differ.
int64_t ScopePrice(const TraderRecord& trader, const Words& words, std::string* item) {
    int64_t price = 0;
    for (const TraderStockEntry& e : trader.stock) {
        TraderRecord one;
        one.stock.push_back(e);
        for (const std::string& s : words) {
            if (!ItemWord(one, s)) continue;
            if (price && price != e.priceCopper) return 0;
            price = e.priceCopper;
            if (item) *item = e.item;
            break;
        }
    }
    return price;
}

std::string Small(int64_t n) {
    if (n < 20) return kUnits[n];
    return std::string(kTens[n / 10]) + (n % 10 ? std::string("-") + kUnits[n % 10] : "");
}
std::string Amount(int64_t copper) {
    std::string out;
    const int64_t gold = copper / 10000, silver = copper / 100 % 100, rest = copper % 100;
    if (gold) out += Small(gold % 100) + " gold ";
    if (silver) out += Small(silver) + " silver ";
    if (rest) out += Small(rest) + (out.empty() ? " copper " : " ");
    out.pop_back();
    return out;
}
std::string Template(const TraderRecord& trader, const std::string& clause, const std::string& context) {
    std::string item;
    int64_t price = ScopePrice(trader, Split(clause), &item);
    if (!price) price = ScopePrice(trader, Split(context), &item);
    if (!price) return "We can talk price over the goods.";
    std::replace(item.begin(), item.end(), '_', ' ');
    return "For " + item + ", " + Amount(price) + " each.";
}

Words Clauses(const std::string& speech) {
    Words out(1);
    for (const char c : speech) {
        if (c == '|') out.emplace_back();
        else out.back() += c;
    }
    return out;
}
}  // namespace

bool Trader_ClauseAgrees(const TraderRecord& trader, const std::string& clause, const std::string& context,
                         int64_t dealQty) {
    for (const char c : clause)
        if ((unsigned char)c >= 0x80 || std::isdigit((unsigned char)c)) return false;
    const Words w = Split(clause);
    std::vector<int64_t> amounts;
    int64_t count = 0;  // goods counted in this clause; -1 when two counts differ
    bool each = false, total = false;
    for (size_t i = 0; i < w.size();) {
        const std::string& s = w[i];
        if (s == "each" || s == "apiece" || s == "per" || s == "piece") each = true;
        if (s == "both" || s == "total" || s == "together" || s == "altogether" || s == "lot") total = true;
        if ((s == "free" && At(w, i + 1) != "to" && (i == 0 || w[i - 1] != "feel")) || s == "double" || s == "twice" ||
            (s == "half" && At(w, i + 1) != "a") || (s == "nothing" && i > 0 && w[i - 1] == "for")) return false;
        size_t end = i;
        int64_t n = Number(w, i, &end);
        if (n < 0) {
            if (Coin(s) && !MetalWord(w, i)) return false;  // a coin word with no number: "a few silver"
            ++i;
            continue;
        }
        if (!Coin(At(w, end)) || MetalWord(w, end)) {
            bool items = false;
            if (Counts(trader, w, i, end, &items)) {
                if (items) count = count && count != n ? -1 : n;
            } else {
                amounts.push_back(n);
            }
            i = end;
            continue;
        }
        // Coins, largest first: "two silver and forty", "a silver twenty".
        int64_t value = 0;
        while (Coin(At(w, end))) {
            const int64_t coin = Coin(At(w, end));
            value += n * coin;
            i = end + 1;
            size_t j = i;
            while (At(w, j) == "," || At(w, j) == "and") ++j;  // "one silver, twenty"
            n = Number(w, j, &end);
            bool items = false;
            if (n < 0 || Counts(trader, w, j, end, &items)) break;
            if (!Coin(At(w, end))) {  // bare remainder: the next smaller coin
                if (coin < 100 || n >= 100) break;  // not a remainder: judged on its own
                value += n * (coin / 100);
                i = end;
            }
        }
        amounts.push_back(value);
    }
    if (amounts.empty()) return true;
    int64_t price = ScopePrice(trader, w, nullptr);
    bool named = false;
    for (const std::string& s : w) named = named || ItemWord(trader, s);
    if (!price && !named) price = ScopePrice(trader, Split(context), nullptr);
    if (!price) return false;
    for (const int64_t a : amounts) {
        const bool unit = !total && (each || count == 0 || count == 1) && a == price;
        const bool counted = !each && count > 1 && a == count * price;
        const bool deal = !each && total && dealQty > 0 && a == dealQty * price;
        if (!unit && !counted && !deal) return false;
    }
    return true;
}

std::string Trader_CheckSpeech(const TraderRecord& trader, const std::string& speech, const std::string& context,
                               int64_t dealQty, int* replaced) {
    std::string out, seen = context, last;
    int bad = 0;
    const Words clauses = Clauses(speech);
    for (const std::string& c : clauses) {
        std::string line = c;
        if (!Trader_ClauseAgrees(trader, c, seen, dealQty)) { line = Template(trader, c, seen); ++bad; }
        seen += " " + c;
        if (line == last) continue;  // two bad clauses in a row: say the template once
        out += (out.empty() ? "" : "|") + line;
        last = line;
    }
    gStats.clauses += (long long)clauses.size();
    gStats.replaced += bad;
    TraceLog(LOG_INFO, "TRADER: price check replaced %d of %d clauses (total %lld of %lld)", bad, (int)clauses.size(),
             gStats.replaced, gStats.clauses);
    if (replaced) *replaced = bad;
    return out;
}

std::string Trader_CheckedPartial(const TraderRecord& trader, const std::string& speech, const std::string& context,
                                  bool closed) {
    std::string out, seen = context;
    const Words clauses = Clauses(speech);
    for (size_t i = 0; i < clauses.size(); ++i) {
        if (i + 1 == clauses.size() && !closed) break;
        if (!Trader_ClauseAgrees(trader, clauses[i], seen)) break;
        seen += " " + clauses[i];
        out += (i ? "|" : "") + clauses[i];
    }
    return out;
}

TraderPriceStats Trader_PriceStats() { return gStats; }

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

// egg 120 copper, shears 180 (the stock file's two items).
static TraderRecord PriceRec() {
    TraderRecord r;
    r.name = "Otto";
    r.stock = {{"egg", 120, 32}, {"shears", 180, 4}};
    return r;
}

TEST(TraderPrice, AgreeingAndHarmlessClausesPass) {
    const TraderRecord r = PriceRec();
    for (const char* c : {"Eggs are one silver twenty each.", "Two eggs for two silver forty.", "A silver twenty an egg.",
             "Egg, one hundred and twenty copper.", "Shears, one silver and eighty.", "One moment, friend.",
             "I walked twelve days with these.", "I have thirty-two eggs.", "No one sells better shears.",
             "Feel free to look.", "Half a day from here.", "I buy no copper ore.", "Two of them, then.",
             "Eggs, one silver, twenty each."})
        EXPECT_TRUE(Trader_ClauseAgrees(r, c, "")) << c;
    EXPECT_TRUE(Trader_ClauseAgrees(r, "One silver twenty each.", "how much for eggs"));
    EXPECT_TRUE(Trader_ClauseAgrees(r, "Two silver forty for both.", "eggs", 2));
}

TEST(TraderPrice, DisagreeingClausesFail) {
    const TraderRecord r = PriceRec();
    for (const char* c : {"Eggs are one silver each.", "Eggs, twelve.", "Eggs for fifty copper.",
             "Two silver forty an egg, each.", "Two eggs for one silver twenty.", "Shears, one silver twenty.",
             "Eggs cost a few silver.", "Take the egg for free.", "Half price on eggs.", "Eggs are one twenty.",
             "Egg, 120 copper.", "One silver twenty, or ninety for you, egg.", "A dozen for the eggs.", "Eggs for fifty, fresh eggs.",
             "Yours for fifty. Eggs are fresh.", "Fifty of your best for an egg."})
        EXPECT_FALSE(Trader_ClauseAgrees(r, c, "")) << c;
    // Two items in play and none named: the amount cannot be tied to one.
    EXPECT_FALSE(Trader_ClauseAgrees(r, "One silver twenty.", "eggs or shears"));
}

TEST(TraderPrice, ReplacesOnlyTheBadClauseWithATemplateThatAgrees) {
    const TraderRecord r = PriceRec();
    const long long before = Trader_PriceStats().replaced;
    int replaced = 0;
    const std::string out = Trader_CheckSpeech(r, "Fine eggs.|Ninety copper each.", "", 2, &replaced);
    EXPECT_EQ(out, "Fine eggs.|For egg, one silver twenty each.");
    EXPECT_EQ(replaced, 1);
    EXPECT_EQ(Trader_PriceStats().replaced, before + 1);
    EXPECT_TRUE(Trader_ClauseAgrees(r, "For egg, one silver twenty each.", ""));
    EXPECT_EQ(Trader_CheckSpeech(r, "Yours for nine.", "", 0), "We can talk price over the goods.");
    TraderRecord dear = r;
    dear.stock = {{"egg", 99999, 1}};
    EXPECT_TRUE(Trader_ClauseAgrees(dear, Trader_CheckSpeech(dear, "An egg for two.", "", 0), ""));
}

TEST(TraderPrice, PartialShowsOnlyFinishedAgreeingClauses) {
    const TraderRecord r = PriceRec();
    EXPECT_EQ(Trader_CheckedPartial(r, "Eggs are nine", "", false), "");
    EXPECT_EQ(Trader_CheckedPartial(r, "Fine eggs.|Nine copper", "", false), "Fine eggs.");
    EXPECT_EQ(Trader_CheckedPartial(r, "Fine eggs.|Nine copper each.|Good day.", "", true), "Fine eggs.");
    EXPECT_EQ(Trader_CheckedPartial(r, "Fine eggs.|Good day.", "", true), "Fine eggs.|Good day.");
}
#endif
