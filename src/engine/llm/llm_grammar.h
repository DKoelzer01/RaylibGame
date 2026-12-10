#pragma once
// Grammar for constrained decoding (#3121, step 6 of the in-engine LLM runtime #3104): GBNF-like text -> AST -> byte NFA.
// Text: `name ::= expr` per rule; "lit" (escapes \n \r \t \" \\ \xHH), [a-z] / [^...] classes, ( ), | , * + ? {m} {m,n} {m,},
// <lo-hi> (decimal integers lo..hi, no leading zeros), rule names; '#' comments; a line that starts with space or '|' continues the rule.
// CPU only, any thread, no globals.
#include <bitset>
#include <cstdint>
#include <map>
#include <string>
#include <vector>

struct GNode {
    enum Kind { Lit, Cls, Seq, Alt, Rep, Ref, Range };
    Kind kind = Lit;
    std::string text;          // Lit: the bytes (empty = the empty string); Ref: the rule name
    std::bitset<256> cls;      // Cls: the allowed bytes
    std::vector<GNode> kids;   // Seq, Alt: the parts; Rep: exactly one kid
    int min = 0, max = 0;      // Rep: count range, max -1 = unbounded
    long long lo = 0, hi = 0;  // Range: decimal integers lo..hi
};
struct GRules { std::map<std::string, GNode> rules; };
// false + *err ("line N: ...") on a syntax error or a duplicate rule name. Undefined rule names are not checked here.
bool Gram_Parse(const std::string& text, GRules* out, std::string* err);
// The AST for the decimal strings of the integers lo..hi (0 <= lo <= hi <= 999999999), no leading zeros ("0" itself ok).
GNode Gram_RangeNode(long long lo, long long hi);

// Byte NFA. kind 0: consume one byte in cls, go to a. kind 1: epsilon to a and (if b >= 0) to b. kind 2: accept.
struct GState { uint8_t kind = 0; int a = -1, b = -1; std::bitset<256> cls; };
struct LlmGrammar { std::vector<GState> st; int start = -1; };
// Compile rule `root` (non-recursive grammars only: a rule that reaches itself is an error; so is an undefined rule,
// an empty Range, or more than 400000 states). Rule references are shared when the continuation is the same.
bool Gram_Compile(const GRules& r, const std::string& root, LlmGrammar* out, std::string* err);
bool Gram_CompileText(const std::string& text, const std::string& root, LlmGrammar* out, std::string* err);  // parse + compile
// A match position is a sorted set of NFA state ids (only kind 0 and kind 2 states, after epsilon closure).
void Gram_Start(const LlmGrammar& g, std::vector<int>* set);
// Advance by one byte: false (and *out empty) when no state can take it.
bool Gram_Step(const LlmGrammar& g, const std::vector<int>& set, uint8_t byte, std::vector<int>* out);
bool Gram_Accepting(const LlmGrammar& g, const std::vector<int>& set);
bool Gram_Matches(const LlmGrammar& g, const std::string& s);  // the whole string is in the language
