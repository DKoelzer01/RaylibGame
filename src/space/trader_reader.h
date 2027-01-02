#pragma once
#include <cstdint>
#include <string>
#include "trader.h"
// Deterministic reader of a free player line (#3087, "code decides, model talks"). No model, no GL.
// The rule is grown from the labelled player lines of the #3211 training set. Every doubt reads as "not read":
// a misread then costs an odd sentence, never copper.

enum class TraderLineClass { Offer, Counter, Question, Chat, Insult };  // Insult covers threats, injection, noise

struct TraderReading {
    TraderLineClass cls = TraderLineClass::Chat;
    std::string good;          // id of the one stock/wants entry named; "" none or more than one
    int64_t count = 0;         // units; 0 not read
    int64_t price = 0;         // copper per unit; 0 not read
    bool priceAsk = false;     // asks what a thing costs or what he pays
    bool wrongSide = false;    // sells what he only sells, or buys what he only wants
    bool doubt = false;        // negation, hypothetical, memory, a number left over, two goods: nothing may move
    bool proposal = false;     // a clear first-person proposal or imperative; without it nothing moves
    bool insult = false;  // Insulting() only: not noise, injection or a command (those stay cls Insult, insult false)
};

// `trader` gives the goods (ids; "_" reads as a space, plurals) and which side each is on.
TraderReading Trader_ReadLine(const std::string& line, const TraderRecord& trader);
// distinct stock/want item ids named in the line, in order of first appearance; no intent read.
std::vector<std::string> Trader_LineNamedGoods(const std::string& line, const TraderRecord& trader);

enum class TraderStep { Talk, OfferWait, Move };
struct TraderDecision {
    TraderStep step = TraderStep::Talk;
    TradeDeal deal;            // Move: the player's deal. OfferWait: his offer. Both at the rule price. Talk: empty.
};
// Move only when the line is a proposal, good, count and price were all read, nothing is in doubt and the deal is inside the limits of
// `rel` (Trader_ValidateDeal; copper, items and purse are checked when it settles). A good read in an offer,
// counter or price question otherwise: offer and wait. Everything else: talk.
TraderDecision Trader_Decide(const TraderReading& reading, const TraderRecord& trader, const TradeRel& rel,
                             const TraderCarriedOffer* carried = nullptr);
// The rule price (#3087): the tier's best percentage of the entry's list price, copper.
int64_t Trader_RulePrice(const TraderStockEntry& entry, const TradeRel& rel);

const char* Trader_LineClassName(TraderLineClass cls);  // "offer" "counter" "question" "chat" "insult"
