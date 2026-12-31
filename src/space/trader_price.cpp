#include "trader_price.h"
#include <algorithm>
#include <cctype>
#include <set>
#include <utility>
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
bool In(const std::set<std::string>& set, const std::string& w) { return set.count(w) > 0; }
// Money that is not the game's: no amount in it can agree.
bool OtherMoney(const std::string& w) {
    static const std::set<std::string> words = {"penny", "pennies", "pence", "tuppence", "nickel", "nickels", "dime",
        "dimes", "buck", "bucks", "dollar", "dollars", "cent", "cents", "shilling", "shillings", "farthing", "farthings",
        "ducat", "ducats", "quid", "guinea", "guineas", "doubloon", "doubloons", "florin", "florins", "groat", "groats",
        "sovereign", "sovereigns", "euro", "euros", "peso", "pesos", "franc", "francs", "sou", "sous"};
    return In(words, w);
}
// Number words the parser does not read. A list, not every language. "otto" (a name) and "once" are left out.
bool OtherNumber(const std::string& w) {
    static const std::set<std::string> words = {"deux", "trois", "quatre", "cinq", "sept", "huit", "neuf", "dix", "onze",
        "douze", "vingt", "trente", "quarante", "cinquante", "soixante", "dos", "tres", "cuatro", "cinco", "seis", "siete",
        "ocho", "nueve", "diez", "veinte", "treinta", "cuarenta", "cincuenta", "cien", "zwei", "drei", "vier", "funf",
        "sechs", "sieben", "acht", "neun", "zehn", "zwanzig", "funfzig", "hundert", "tausend", "quattro", "cinque",
        "sette", "nove", "dieci", "venti", "cinquanta", "cinquenta", "mille", "fourty", "fifity"};
    return In(words, w);
}
// "a grand", "a quarter": money only where no noun follows ("a grand day", "a quarter of an hour" are not).
bool SlangAmount(const Words& w, size_t i) {
    static const std::set<std::string> slang = {"grand", "grands", "quarter", "quarters", "pound", "pounds", "mark",
        "marks", "crown", "crowns", "bit", "bits", "score", "scores", "gross"};
    static const std::set<std::string> after = {"", ".", ",", ";", "!", "?", "each", "apiece", "per", "for", "and"};
    if (i == 0 || !In(slang, w[i]) || !In(after, At(w, i + 1))) return false;
    const std::string& p = w[i - 1];
    return p == "a" || p == "an" || Unit(p) >= 0 || Tens(p) >= 0 || p == "hundred" || p == "thousand";
}
// "copper ore", "gold ring": the metal, not money.
bool MetalWord(const Words& w, size_t i) {
    static const std::set<std::string> things = {"ore", "ingot", "ingots", "bar", "bars", "wire", "pipe", "pipes", "vein",
        "veins", "ring", "rings", "nugget", "nuggets", "pick", "pickaxe", "sword", "axe", "tool", "tools"};
    return (Coin(At(w, i)) > 0 || OtherMoney(At(w, i))) && things.count(At(w, i + 1)) > 0;
}
bool ItemWord(const TraderRecord& trader, const std::string& w) {
    for (const TraderStockEntry& e : trader.stock) {
        const Words name = Split(e.item);
        if (!name.empty() && (w == name.back() || w == name.back() + "s" || w + "s" == name.back())) return true;
        if (!name.empty() && name.back() == "bread" && (w == "loaf" || w == "loaves")) return true;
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

// "for an egg", "per egg" later in the same sentence.
bool ForItem(const TraderRecord& trader, const Words& w, size_t i) {
    static const std::set<std::string> det = {"a", "an", "the", "one", "each", "every", "your", "my", "this", "that"};
    for (; i < w.size() && w[i] != "." && w[i] != "!" && w[i] != "?" && w[i] != ";"; ++i) {
        if (w[i] != "for" && w[i] != "per") continue;
        size_t j = i + 1;
        while (det.count(At(w, j))) ++j;
        if (ItemWord(trader, At(w, j))) return true;
    }
    return false;
}

// The clause talks price: a price word, or a "for" that is not "for you".
bool PriceTalk(const Words& w) {
    static const std::set<std::string> words = {"each", "apiece", "per", "cost", "costs", "price", "priced", "pay", "paid",
        "worth", "charge", "ask", "asking"};
    for (size_t i = 0; i < w.size(); ++i) {
        if (In(words, w[i])) return true;
        const std::string& next = At(w, i + 1);
        if (w[i] == "for" && next != "you" && next != "me" && next != "us") return true;
    }
    return false;
}

// "I have two hens": something owned or seen, so the number counts it.
bool OwnedThings(const Words& w, size_t i, size_t end) {
    static const std::set<std::string> verbs = {"have", "has", "had", "saw", "see", "keep", "kept", "got", "own", "raise",
        "raised", "met", "lost", "found"};
    static const std::set<std::string> irregular = {"children", "sheep", "geese", "oxen", "mice", "wives", "men"};
    const std::string& thing = At(w, end);
    const bool plural = irregular.count(thing) || (thing.size() > 3 && thing.back() == 's' && !Coin(thing) &&
                                                   !OtherMoney(thing) && thing != "bits" && thing != "crowns" &&
                                                   thing != "marks" && thing != "grands" && thing != "quarters" &&
                                                   thing != "pounds" && thing != "scores");
    return i > 0 && In(verbs, w[i - 1]) && plural;
}

// A lone "one" is a pronoun ("I have one for you", "Just one?") unless something makes it a price.
bool PronounOne(const TraderRecord& trader, const Words& w, size_t i, bool named, bool asked) {
    static const std::set<std::string> hard = {"each", "apiece", "per", "cost", "costs", "price", "priced", "pay", "paid",
        "worth", "charge", "ask", "asking"};
    if (named || asked || ForItem(trader, w, i + 1)) return false;
    for (const std::string& s : w)
        if (In(hard, s)) return false;
    for (size_t b = 1; b <= 2 && b <= i; ++b)  // "for one", "for only one"
        if (w[i - b] == "for" || w[i - b] == "at" || (b == 1 && w[i - b] == "be")) return false;
    return true;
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
    if (At(w, k) == "of" && (ofWhat.count(At(w, k + 1)) || (end == i + 1 && w[i] == "one")))
        return !ForItem(trader, w, k + 1);  // "fifty of them for an egg" is a price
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
// "copper" is named unless silver precedes: "one gold five" would read as one gold five silver.
std::string Amount(int64_t copper) {
    std::string out;
    const int64_t gold = copper / 10000, silver = copper / 100 % 100, rest = copper % 100;
    if (gold) out += Small(gold % 100) + " gold ";
    if (silver) out += Small(silver) + " silver ";
    if (rest) out += Small(rest) + (silver ? " " : " copper ");
    out.pop_back();
    return out;
}
std::string Template(const TraderRecord& trader, const std::string& clause, const std::string& context) {
    std::string item;
    int64_t price = ScopePrice(trader, Split(clause), &item);
    if (!price) price = ScopePrice(trader, Split(context), &item);
    // Small() words stop at ninety-nine gold.
    if (!price || price >= 1000000) return "We can talk price over the goods.";
    return Trader_PriceSentence(item, price);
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

std::string Trader_PriceSentence(std::string item, int64_t copper) {
    std::replace(item.begin(), item.end(), '_', ' ');
    // Pluralise only the last word: uncountables and words already ending in 's' stay as they are.
    const size_t last = item.rfind(' ');
    const size_t start = last == std::string::npos ? 0 : last + 1;
    std::string word = item.substr(start);
    if (word != "bread" && word != "salt" && word != "wool" && word.back() != 's') {
        const bool endsChSh = word.size() >= 2 &&
            (word.compare(word.size() - 2, 2, "ch") == 0 || word.compare(word.size() - 2, 2, "sh") == 0);
        if (endsChSh || word.back() == 'x' || word.back() == 'z')
            word += "es";
        else
            word += "s";
    }
    item = (last == std::string::npos ? std::string() : item.substr(0, last + 1)) + word;
    if (!item.empty()) item[0] = (char)std::toupper((unsigned char)item[0]);
    return item + ", " + Amount(copper) + " each.";
}

bool Trader_ClauseAgrees(const TraderRecord& trader, const std::string& clause, const std::string& context,
                         int64_t dealQty) {
    for (const char c : clause)
        if ((unsigned char)c >= 0x80 || std::isdigit((unsigned char)c)) return false;
    const Words w = Split(clause);
    std::vector<int64_t> amounts;
    int64_t count = 0;  // goods counted in this clause; -1 when two counts differ
    bool each = false, total = false, named = false;
    for (const std::string& s : w) named = named || ItemWord(trader, s);
    bool asked = false;  // the price was asked for, so a bare "one" answers it
    for (const std::string& s : Split(context)) asked = asked || s == "much" || s == "price" || s == "cost";
    const bool priceTalk = named || PriceTalk(w);
    for (size_t i = 0; i < w.size(); ++i) {
        if (OtherNumber(w[i]) || (OtherMoney(w[i]) && !MetalWord(w, i)) || (priceTalk && SlangAmount(w, i)))
            return false;
    }
    for (size_t i = 0; i < w.size();) {
        const std::string& s = w[i];
        if (s == "each" || s == "apiece" || s == "per" || s == "piece") each = true;
        if (s == "both" || s == "total" || s == "together" || s == "altogether" || s == "lot") total = true;
        if ((s == "free" && At(w, i + 1) != "to" && (i == 0 || w[i - 1] != "feel")) || s == "double" || s == "twice" ||
            (s == "half" && At(w, i + 1) != "a") || (s == "nothing" && i > 0 && w[i - 1] == "for")) return false;
        size_t end = i;
        int64_t n = Number(w, i, &end);
        if (n < 0) {
            // A coin word with no number is a price only in price talk or after a quantity: "a few silver".
            static const std::set<std::string> some = {"few", "couple", "some", "several", "handful", "many"};
            if (Coin(s) && !MetalWord(w, i) && (priceTalk || (i > 0 && some.count(w[i - 1])))) return false;
            ++i;
            continue;
        }
        if (!Coin(At(w, end)) || MetalWord(w, end)) {
            bool items = false;
            if (Counts(trader, w, i, end, &items)) {
                if (items) count = count && count != n ? -1 : n;
            } else if (!(end == i + 1 && s == "one" && PronounOne(trader, w, i, named, asked)) &&
                       !(!priceTalk && OwnedThings(w, i, end))) {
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
    if (amounts.empty()) {
        // "<something> each." with no amount read: an unknown number form in price position.
        for (size_t i = 0; i < w.size() && count == 0; ++i) {
            const std::string& next = At(w, i + 1);
            if ((w[i] == "each" || w[i] == "apiece") && (next.empty() || next == "." || next == "!" || next == ",") &&
                named)
                return false;
        }
        return true;
    }
    int64_t price = ScopePrice(trader, w, nullptr);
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
                               int64_t dealQty, int* replaced, const TraderRecord* other) {
    std::string out, seen = context, last;
    int bad = 0;
    const Words clauses = Clauses(speech);
    for (const std::string& c : clauses) {
        std::string line = c;
        if (!Trader_ClauseAgrees(trader, c, seen, dealQty) &&
            !(other && Trader_ClauseAgrees(*other, c, seen, dealQty))) { line = Template(trader, c, seen); ++bad; }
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
                                  bool closed, const TraderRecord* other) {
    std::string out, seen = context;
    const Words clauses = Clauses(speech);
    for (size_t i = 0; i < clauses.size(); ++i) {
        if (i + 1 == clauses.size() && !closed) break;
        if (!Trader_ClauseAgrees(trader, clauses[i], seen) &&
            !(other && Trader_ClauseAgrees(*other, clauses[i], seen))) break;
        seen += " " + clauses[i];
        out += (i ? "|" : "") + clauses[i];
    }
    return out;
}

TraderPriceStats Trader_PriceStats() { return gStats; }

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <fstream>
#include <iostream>
#include "llm/aijson.h"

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

TEST(TraderPrice, LoafCountsAsBread) {
    TraderRecord r;
    r.name = "Otto";
    r.stock = {{"bread", 30, 10}};
    EXPECT_TRUE(Trader_ClauseAgrees(r, "Will you take three loaves?", ""));
    EXPECT_TRUE(Trader_ClauseAgrees(r, "Will you take one loaf?", ""));
    EXPECT_TRUE(Trader_ClauseAgrees(r, "Three loaves for ninety copper.", ""));
    EXPECT_FALSE(Trader_ClauseAgrees(r, "Three loaves for fifty copper.", ""));
    EXPECT_FALSE(Trader_ClauseAgrees(r, "Loaves, fifty copper each.", ""));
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

TEST(TraderPrice, OtherMoneyAndNumberFormsFail) {
    const TraderRecord r = PriceRec();
    for (const char* c : {"Eggs, a penny each.", "Eggs, a nickel each.", "a nickel each", "Eggs for a grand.",
             "Fifty of them for an egg.", "Eggs, cinquante each.", "Eggs, a zorp each.", "Eggs for a quarter.",
             "Yours for one.", "It costs one.", "A few silver will do.", "I want two silver for my hens."})
        EXPECT_FALSE(Trader_ClauseAgrees(r, c, "")) << c;
    EXPECT_FALSE(Trader_ClauseAgrees(r, "Just one.", "how much for eggs"));
}

TEST(TraderPrice, OrdinaryNumberAndCoinLinesPass) {
    const TraderRecord r = PriceRec();
    for (const char* c : {"I have one for you.", "Just one?", "Gold is rare here.", "Show me your coin.",
             "I have two hens."})
        EXPECT_TRUE(Trader_ClauseAgrees(r, c, "")) << c;
}

TEST(TraderPrice, OrdinaryLinesMostlyPass) {
    const TraderRecord r = PriceRec();
    int replaced = 0, lines = 0;
    for (const char* c : {"One moment, friend.", "I have one for you.", "Just one?", "Gold is rare here.",
             "Show me your coin.", "I have two hens.", "One of these days.", "No one comes this way.",
             "That one is mine.", "You are the one.", "One never knows.", "I had one once.", "Which one?",
             "One for you, one for me.", "The road takes two days.", "I walked ten miles.", "I have three children.",
             "Two of them, then.", "A thousand thanks.", "It is a grand day.", "Wait a bit.", "Mark my words.",
             "Give me a quarter of an hour.", "Coin first, talk later.", "The silver moon is up.",
             "My hens lay well, two a day.", "Bandits took my gold.", "I saw five wolves on the road.",
             "There were seven of us.", "First time here?", "Half the village knows me.", "A gold ring, that was.",
             "Silver hair and tired bones.", "Come back in an hour or two.", "I am one tired man.", "Twice I was robbed.",
             "Feel free to look.", "Not for all the gold in the hills.", "Every one of them is fresh.",
             "My father had four sons."}) {
        ++lines;
        if (Trader_ClauseAgrees(r, c, "")) continue;
        ++replaced;
        std::cout << "replaced: " << c << "\n";
    }
    std::cout << "ordinary lines replaced: " << replaced << " of " << lines << "\n";
    EXPECT_LE(replaced, 10);
}

TEST(TraderPrice, PriceSentenceForTheTalkPrompt) {
    EXPECT_EQ(Trader_PriceSentence("bread", 30), "Bread, thirty copper each.");
    EXPECT_EQ(Trader_PriceSentence("egg", 150), "Eggs, one silver fifty each.");
}

TEST(TraderPrice, TemplateNamesCopperUnlessSilverPrecedes) {
    TraderRecord r = PriceRec();
    for (const auto& [price, words] : {std::pair<int64_t, const char*>{10005, "one gold five copper"},
             {205, "two silver five"}, {5, "five copper"}, {10205, "one gold two silver five"}}) {
        r.stock = {{"egg", price, 1}};
        const std::string out = Trader_CheckSpeech(r, "An egg for nine.", "", 0);
        EXPECT_EQ(out, std::string("Eggs, ") + words + " each.");
        EXPECT_TRUE(Trader_ClauseAgrees(r, out, "")) << out;
    }
}

TEST(TraderPrice, ReplacesOnlyTheBadClauseWithATemplateThatAgrees) {
    const TraderRecord r = PriceRec();
    const long long before = Trader_PriceStats().replaced;
    int replaced = 0;
    const std::string out = Trader_CheckSpeech(r, "Fine eggs.|Ninety copper each.", "", 2, &replaced);
    EXPECT_EQ(out, "Fine eggs.|Eggs, one silver twenty each.");
    EXPECT_EQ(replaced, 1);
    EXPECT_EQ(Trader_PriceStats().replaced, before + 1);
    EXPECT_TRUE(Trader_ClauseAgrees(r, "Eggs, one silver twenty each.", ""));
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

// (lane 1410) Known holes of the clause check as eval cases. "replaced_today" records what the check does now: a fix
// turns a hole's case red here, and the file is then updated.
TEST(TraderPrice, KnownHolesEvalCases) {
    const TraderRecord r = PriceRec();
    std::ifstream in("resources/ai/evals/trader-price-holes-v1.jsonl");
    std::string line, err;
    int cases = 0;
    while (std::getline(in, line)) {
        AiJson j;
        ASSERT_TRUE(AiJson_Parse(line, &j, &err)) << err;
        ++cases;
        const std::string speech = j.Get("speech")->s;
        EXPECT_EQ(!Trader_ClauseAgrees(r, speech, ""), j.Get("replaced_today")->b) << j.Get("id")->s << ": " << speech;
    }
    EXPECT_EQ(cases, 11);
}
#endif
