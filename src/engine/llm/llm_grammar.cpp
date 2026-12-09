// Grammar for constrained decoding (#3121, step 6 of the in-engine LLM runtime #3104).
// See llm/llm_grammar.h.
#include "llm/llm_grammar.h"
#include <algorithm>
#include <cctype>
#include <set>
#include <vector>

namespace {
struct GP {
    const std::string& s; size_t pos; bool hasError; std::string errorMsg;
    GP(const std::string& str) : s(str), pos(0), hasError(false) {}
    
    void skipWs() { while (pos < s.size() && (s[pos] == ' ' || s[pos] == '\t')) ++pos; }
    bool atEnd() { skipWs(); return pos >= s.size(); }
    char peek() { skipWs(); return pos < s.size() ? s[pos] : '\0'; }
    
    // Parse a single hex digit [0-9a-fA-F], returns -1 on failure
    int hexDigit() {
        if (pos >= s.size()) return -1;
        char c = s[pos];
        if (c >= '0' && c <= '9') return c - '0';
        if (c >= 'a' && c <= 'f') return c - 'a' + 10;
        if (c >= 'A' && c <= 'F') return c - 'A' + 10;
        return -1;
    }
    
    bool parseLit(std::string* out) {
        std::string result;
        while (pos < s.size() && s[pos] != '"') {
            if (s[pos] == '\\') {
                ++pos;
                if (pos >= s.size()) { hasError = true; errorMsg = "unterminated literal"; return false; }
                char c = s[pos++];
                switch (c) {
                    case 'n': result += '\n'; break;
                    case 'r': result += '\r'; break;
                    case 't': result += '\t'; break;
                    case '"': result += '"'; break;
                    case '\\': result += '\\'; break;
                    case 'x': {
                        int hi = hexDigit(); if (hi < 0) { hasError = true; errorMsg = "bad escape"; return false; } ++pos;
                        int lo = hexDigit(); if (lo < 0) { hasError = true; errorMsg = "bad escape"; return false; } ++pos;
                        result += static_cast<char>(hi * 16 + lo);
                        break;
                    }
                    default: hasError = true; errorMsg = "bad escape"; return false;
                }
            } else result += s[pos++];
        }
        if (pos >= s.size()) { hasError = true; errorMsg = "unterminated literal"; return false; }
        ++pos; *out = result; return true;
    }
    
    bool parseName(std::string* out) {
        if (pos >= s.size()) return false;
        char c = s[pos];
        if (!std::isalpha(static_cast<unsigned char>(c)) && c != '_') return false;
        std::string name; name += s[pos++];
        while (pos < s.size()) {
            c = s[pos];
            if (std::isalnum(static_cast<unsigned char>(c)) || c == '_' || c == '-') name += s[pos++];
            else break;
        }
        *out = name; return true;
    }
    
    // Parse a single byte or escape inside a character class; returns false on error
    bool parseClassByte(char* out) {
        if (pos >= s.size()) { hasError = true; errorMsg = "unterminated class"; return false; }
        if (s[pos] == '\\') {
            ++pos;
            if (pos >= s.size()) { hasError = true; errorMsg = "unterminated class"; return false; }
            char c = s[pos++];
            switch (c) {
                case 'n': *out = '\n'; return true;
                case 'r': *out = '\r'; return true;
                case 't': *out = '\t'; return true;
                case '"': *out = '"'; return true;
                case '\\': *out = '\\'; return true;
                case ']': *out = ']'; return true;
                case '^': *out = '^'; return true;
                case '-': *out = '-'; return true;
                case 'x': {
                    int hi = hexDigit(); if (hi < 0) { hasError = true; errorMsg = "bad escape"; return false; } ++pos;
                    int lo = hexDigit(); if (lo < 0) { hasError = true; errorMsg = "bad escape"; return false; } ++pos;
                    *out = static_cast<char>(hi * 16 + lo);
                    return true;
                }
                default: hasError = true; errorMsg = "bad escape"; return false;
            }
        }
        *out = s[pos++];
        return true;
    }
    
    GNode parseClass() {
        // pos is at '['
        ++pos; // skip '['
        bool negate = false;
        if (pos < s.size() && s[pos] == '^') { negate = true; ++pos; }
        
        std::bitset<256> cls;
        bool hasItems = false;
        
        while (pos < s.size() && s[pos] != ']') {
            char lo;
            if (!parseClassByte(&lo)) return GNode();
            hasItems = true;
            
            // Check for range a-b
            if (pos < s.size() && s[pos] == '-' && pos + 1 < s.size() && s[pos + 1] != ']') {
                ++pos; // skip '-'
                char hi;
                if (!parseClassByte(&hi)) return GNode();
                if (static_cast<unsigned char>(lo) > static_cast<unsigned char>(hi)) {
                    hasError = true; errorMsg = "bad class range"; return GNode();
                }
                for (int b = static_cast<unsigned char>(lo); b <= static_cast<unsigned char>(hi); ++b)
                    cls.set(b);
            } else {
                cls.set(static_cast<unsigned char>(lo));
            }
        }
        
        if (pos >= s.size()) { hasError = true; errorMsg = "unterminated class"; return GNode(); }
        ++pos; // skip ']'
        
        if (!hasItems) { hasError = true; errorMsg = "empty class"; return GNode(); }
        if (negate) cls.flip();
        
        GNode n; n.kind = GNode::Cls; n.cls = cls; return n;
    }
    
    GNode parseRange() {
        // pos is at '<'
        ++pos; // skip '<'
        
        // Parse lo (1-9 digits)
        long long lo = 0; int loDigits = 0;
        while (pos < s.size() && s[pos] >= '0' && s[pos] <= '9') {
            lo = lo * 10 + (s[pos] - '0');
            ++pos; ++loDigits;
        }
        if (loDigits == 0 || loDigits > 9) { hasError = true; errorMsg = "bad range"; return GNode(); }
        
        if (pos >= s.size() || s[pos] != '-') { hasError = true; errorMsg = "bad range"; return GNode(); }
        ++pos; // skip '-'
        
        // Parse hi (1-9 digits)
        long long hi = 0; int hiDigits = 0;
        while (pos < s.size() && s[pos] >= '0' && s[pos] <= '9') {
            hi = hi * 10 + (s[pos] - '0');
            ++pos; ++hiDigits;
        }
        if (hiDigits == 0 || hiDigits > 9) { hasError = true; errorMsg = "bad range"; return GNode(); }
        
        if (pos >= s.size() || s[pos] != '>') { hasError = true; errorMsg = "bad range"; return GNode(); }
        ++pos; // skip '>'
        
        if (lo > hi) { hasError = true; errorMsg = "bad range"; return GNode(); }
        
        GNode n; n.kind = GNode::Range; n.lo = lo; n.hi = hi; return n;
    }
    
    GNode atom() {
        skipWs();
        if (pos >= s.size()) { hasError = true; errorMsg = "unexpected end"; return GNode(); }
        char c = s[pos];
        if (c == '{' || c == '*' || c == '+' || c == '?') {
            hasError = true; errorMsg = "unsupported"; return GNode();
        }
        if (c == '[') return parseClass();
        if (c == '<') return parseRange();
        if (c == '"') {
            ++pos; GNode n; n.kind = GNode::Lit;
            if (!parseLit(&n.text)) { n.text = ""; }
            return n;
        }
        if (c == '(') {
            ++pos; GNode n = expr(); skipWs();
            if (pos < s.size() && s[pos] == ')') ++pos;
            else { hasError = true; errorMsg = "expected ')'"; }
            return n;
        }
        GNode n; std::string name;
        if (parseName(&name)) { n.kind = GNode::Ref; n.text = name; return n; }
        hasError = true; errorMsg = "unexpected character"; return n;
    }
    
    GNode item() {
        GNode base = atom();
        if (hasError) return base;
        
        // Check for suffix (spaces allowed before it)
        skipWs();
        if (pos >= s.size()) return base;
        
        char c = s[pos];
        if (c == '*') {
            ++pos;
            GNode rep; rep.kind = GNode::Rep; rep.min = 0; rep.max = -1;
            rep.kids.push_back(base);
            return rep;
        }
        if (c == '+') {
            ++pos;
            GNode rep; rep.kind = GNode::Rep; rep.min = 1; rep.max = -1;
            rep.kids.push_back(base);
            return rep;
        }
        if (c == '?') {
            ++pos;
            GNode rep; rep.kind = GNode::Rep; rep.min = 0; rep.max = 1;
            rep.kids.push_back(base);
            return rep;
        }
        if (c == '{') {
            ++pos;
            // Parse count m
            int m = 0;
            if (pos >= s.size() || s[pos] < '0' || s[pos] > '9') {
                hasError = true; errorMsg = "bad repeat"; return GNode();
            }
            while (pos < s.size() && s[pos] >= '0' && s[pos] <= '9') {
                m = m * 10 + (s[pos] - '0');
                ++pos;
            }
            if (m > 1000) {
                hasError = true; errorMsg = "bad repeat"; return GNode();
            }
            
            // Check for comma (m,n or m,) or just }
            if (pos >= s.size() || s[pos] != '}') {
                if (pos >= s.size() || s[pos] != ',') {
                    hasError = true; errorMsg = "bad repeat"; return GNode();
                }
                ++pos; // skip comma
                
                // Check if n is present or just }
                if (pos >= s.size() || s[pos] == '}') {
                    // {m,}
                    if (pos < s.size()) ++pos; // skip }
                    GNode rep; rep.kind = GNode::Rep; rep.min = m; rep.max = -1;
                    rep.kids.push_back(base);
                    return rep;
                }
                
                // Parse n
                int n = 0;
                if (s[pos] < '0' || s[pos] > '9') {
                    hasError = true; errorMsg = "bad repeat"; return GNode();
                }
                while (pos < s.size() && s[pos] >= '0' && s[pos] <= '9') {
                    n = n * 10 + (s[pos] - '0');
                    ++pos;
                }
                if (n > 1000) {
                    hasError = true; errorMsg = "bad repeat"; return GNode();
                }
                
                // Check for closing brace
                if (pos >= s.size() || s[pos] != '}') {
                    hasError = true; errorMsg = "bad repeat"; return GNode();
                }
                ++pos;
                
                // Validate m <= n
                if (m > n) {
                    hasError = true; errorMsg = "bad repeat"; return GNode();
                }
                
                GNode rep; rep.kind = GNode::Rep; rep.min = m; rep.max = n;
                rep.kids.push_back(base);
                return rep;
            }
            
            // {m}
            ++pos; // skip }
            GNode rep; rep.kind = GNode::Rep; rep.min = m; rep.max = m;
            rep.kids.push_back(base);
            return rep;
        }
        
        return base;
    }
    
    GNode seq() {
        std::vector<GNode> items;
        while (!atEnd()) {
            char c = peek();
            if (c == '|' || c == ')') break;
            GNode it = item();
            if (hasError) return GNode();
            items.push_back(it);
            if (atEnd() || peek() == '|' || peek() == ')') break;
        }
        if (items.empty()) { hasError = true; errorMsg = "empty sequence"; return GNode(); }
        if (items.size() == 1) return items[0];
        GNode n; n.kind = GNode::Seq; n.kids = items; return n;
    }
    
    GNode expr() {
        std::vector<GNode> alts;
        while (true) {
            GNode seqNode = seq();
            if (hasError) return GNode();
            alts.push_back(seqNode);
            skipWs();
            if (pos < s.size() && s[pos] == '|') ++pos;
            else break;
        }
        if (alts.empty()) { hasError = true; errorMsg = "empty expression"; return GNode(); }
        if (alts.size() == 1) return alts[0];
        GNode n; n.kind = GNode::Alt; n.kids = alts; return n;
    }
};
} // namespace

bool Gram_Parse(const std::string& text, GRules* out, std::string* err) {
    out->rules.clear(); err->clear();
    
    std::vector<std::string> lines; std::string line;
    for (char c : text) {
        if (c == '\r') continue;
        if (c == '\n') { lines.push_back(line); line.clear(); }
        else line += c;
    }
    if (!line.empty()) lines.push_back(line);
    
    std::string currentRule, currentExpr; int currentRuleLine = 0; bool hasCurrentRule = false;
    
    for (size_t i = 0; i < lines.size(); ++i) {
        const std::string& raw = lines[i]; int lineNum = static_cast<int>(i) + 1;
        
        // Strip comments outside strings and character classes
        std::string cleaned; bool inString = false, inClass = false;
        for (size_t j = 0; j < raw.size(); ++j) {
            char c = raw[j];
            if (c == '\\' && j + 1 < raw.size()) { cleaned += c; cleaned += raw[j+1]; ++j; continue; }
            if (inClass) {
                if (c == ']') inClass = false;
                cleaned += c;
            } else if (c == '"' && (j == 0 || raw[j-1] != '\\')) { inString = !inString; cleaned += c; }
            else if (c == '[') { inClass = true; cleaned += c; }
            else if (c == '#' && !inString) break;
            else cleaned += c;
        }
        
        bool isCont = !cleaned.empty() && (cleaned[0] == ' ' || cleaned[0] == '\t' || cleaned[0] == '|');
        bool isBlank = true; for (char c : cleaned) if (c != ' ' && c != '\t') { isBlank = false; break; }
        if (isBlank) continue;
        
        if (isCont) {
            if (!hasCurrentRule) { *err = "line " + std::to_string(lineNum) + ": continuation before any rule"; return false; }
            currentExpr += " " + cleaned;
        } else {
            if (hasCurrentRule) {
                GP parser(currentExpr); GNode node = parser.expr();
                if (parser.hasError) { *err = "line " + std::to_string(currentRuleLine) + ": " + parser.errorMsg; return false; }
                parser.skipWs();
                if (parser.pos < parser.s.size()) { *err = "line " + std::to_string(currentRuleLine) + ": unexpected character"; return false; }
                if (out->rules.find(currentRule) != out->rules.end()) { *err = "line " + std::to_string(currentRuleLine) + ": duplicate rule name"; return false; }
                out->rules[currentRule] = node;
            }
            
            currentRule.clear(); currentExpr.clear(); hasCurrentRule = false;
            size_t sepPos = cleaned.find("::=");
            if (sepPos == std::string::npos) { *err = "line " + std::to_string(lineNum) + ": bad rule line"; return false; }
            
            std::string name = cleaned.substr(0, sepPos);
            while (!name.empty() && (name.back() == ' ' || name.back() == '\t')) name.pop_back();
            currentExpr = cleaned.substr(sepPos + 3);
            
            if (name.empty()) { *err = "line " + std::to_string(lineNum) + ": bad rule line"; return false; }
            char first = name[0];
            if (!std::isalpha(static_cast<unsigned char>(first)) && first != '_') { *err = "line " + std::to_string(lineNum) + ": bad rule line"; return false; }
            for (size_t k = 1; k < name.size(); ++k) {
                char c = name[k];
                if (!std::isalnum(static_cast<unsigned char>(c)) && c != '_' && c != '-') { *err = "line " + std::to_string(lineNum) + ": bad rule line"; return false; }
            }
            
            currentRule = name; currentRuleLine = lineNum; hasCurrentRule = true;
        }
    }
    
    if (hasCurrentRule) {
        GP parser(currentExpr); GNode node = parser.expr();
        if (parser.hasError) { *err = "line " + std::to_string(currentRuleLine) + ": " + parser.errorMsg; return false; }
        parser.skipWs();
        if (parser.pos < parser.s.size()) { *err = "line " + std::to_string(currentRuleLine) + ": unexpected character"; return false; }
        if (out->rules.find(currentRule) != out->rules.end()) { *err = "line " + std::to_string(currentRuleLine) + ": duplicate rule name"; return false; }
        out->rules[currentRule] = node;
    }
    
    return true;
}

namespace {
// ---- Gram_RangeNode helpers: the AST for the decimal strings of lo..hi (no leading zeros) ----

// The number of decimal digits of v (v >= 0); 0 has one digit.
int RangeDigits(long long v) {
    int d = 1;
    while (v >= 10) { v /= 10; ++d; }
    return d;
}

// 10^n, n <= 9 (hi <= 999999999).
long long RangePow10(int n) {
    long long p = 1;
    for (int i = 0; i < n; ++i) p *= 10;
    return p;
}

// The Cls node for the single digit d ('0'..'9').
GNode RangeDigitCls(char d) {
    GNode n; n.kind = GNode::Cls; n.cls.set(static_cast<unsigned char>(d)); return n;
}

// The Cls node for the digits lo..hi inclusive.
GNode RangeDigitClsRange(char lo, char hi) {
    GNode n; n.kind = GNode::Cls;
    for (char d = lo; d <= hi; ++d) n.cls.set(static_cast<unsigned char>(d));
    return n;
}

// R(A, B): the AST for the n-digit strings A..B (A, B decimal text of equal length n >= 1, no leading zeros).
GNode RangeSameLength(const std::string& a, const std::string& b) {
    if (a.size() == 1) return RangeDigitClsRange(a[0], b[0]);
    if (a[0] == b[0]) {
        // Same first digit: that digit, then the tails.
        GNode n; n.kind = GNode::Seq;
        n.kids.push_back(RangeDigitCls(a[0]));
        n.kids.push_back(RangeSameLength(a.substr(1), b.substr(1)));
        return n;
    }
    // Different first digits: below A[0] | the open middle | above B[0].
    std::string nines(a.size() - 1, '9');
    std::string zeros(a.size() - 1, '0');
    GNode n; n.kind = GNode::Alt;
    GNode low; low.kind = GNode::Seq;
    low.kids.push_back(RangeDigitCls(a[0]));
    low.kids.push_back(RangeSameLength(a.substr(1), nines));
    n.kids.push_back(low);
    if (b[0] - a[0] > 1) {
        // A middle first digit: any n-1 digits after it.
        GNode mid; mid.kind = GNode::Seq;
        GNode rep; rep.kind = GNode::Rep; rep.min = static_cast<int>(a.size()) - 1; rep.max = static_cast<int>(a.size()) - 1;
        rep.kids.push_back(RangeDigitClsRange('0', '9'));
        mid.kids.push_back(RangeDigitClsRange(static_cast<char>(a[0] + 1), static_cast<char>(b[0] - 1)));
        mid.kids.push_back(rep);
        n.kids.push_back(mid);
    }
    GNode high; high.kind = GNode::Seq;
    high.kids.push_back(RangeDigitCls(b[0]));
    high.kids.push_back(RangeSameLength(zeros, b.substr(1)));
    n.kids.push_back(high);
    return n;
}
} // namespace

// The AST for the decimal strings of the integers lo..hi (0 <= lo <= hi <= 999999999), no leading zeros.
GNode Gram_RangeNode(long long lo, long long hi) {
    std::vector<GNode> byLength;
    for (int L = RangeDigits(lo); L <= RangeDigits(hi); ++L) {
        // The L-digit strings of the range: no leading zero, so from 10^(L-1) (but 0 itself at L == 1).
        long long a = (L == 1) ? 0 : RangePow10(L - 1);
        if (a < lo) a = lo;
        long long b = RangePow10(L) - 1;
        if (b > hi) b = hi;
        if (a > b) continue;
        std::string sa = std::to_string(a), sb = std::to_string(b);
        byLength.push_back(RangeSameLength(sa, sb));
    }
    if (byLength.size() == 1) return byLength[0];
    GNode n; n.kind = GNode::Alt; n.kids = byLength; return n;
}

namespace {
// The epsilon closure of the seed states: follow every kind-1 state's a (and b when b >= 0), then keep only the
// kind 0 and kind 2 states, sorted ascending and unique (a match position is such a set).
void Gram_Closure(const LlmGrammar& g, const std::vector<int>& seeds, std::vector<int>* out) {
    out->clear();
    std::vector<char> visited(g.st.size(), 0);
    std::vector<int> stack(seeds);
    for (size_t i = 0; i < stack.size(); ++i) {
        int s = stack[i];
        if (s < 0 || s >= static_cast<int>(g.st.size()) || visited[s]) continue;
        visited[s] = 1;
        const GState& st = g.st[s];
        if (st.kind == 0 || st.kind == 2) out->push_back(s);
        else if (st.kind == 1) {
            stack.push_back(st.a);
            if (st.b >= 0) stack.push_back(st.b);
        }
    }
    std::sort(out->begin(), out->end());
    out->erase(std::unique(out->begin(), out->end()), out->end());
}
} // namespace

// The match position before any byte: the closure of the start state (empty when the grammar has no start state).
void Gram_Start(const LlmGrammar& g, std::vector<int>* set) {
    std::vector<int> seeds;
    if (g.start >= 0) seeds.push_back(g.start);
    Gram_Closure(g, seeds, set);
}

// Advance the match position by one byte. *out must not alias `set`: the seeds are read while *out is written.
bool Gram_Step(const LlmGrammar& g, const std::vector<int>& set, uint8_t byte, std::vector<int>* out) {
    out->clear();
    std::vector<int> seeds;
    for (int s : set) {
        if (s < 0 || s >= static_cast<int>(g.st.size())) continue;
        const GState& st = g.st[s];
        if (st.kind == 0 && st.cls.test(byte)) seeds.push_back(st.a);
    }
    Gram_Closure(g, seeds, out);
    return !out->empty();
}

// true when some state of the match position accepts (kind 2).
bool Gram_Accepting(const LlmGrammar& g, const std::vector<int>& set) {
    for (int s : set) {
        if (s >= 0 && s < static_cast<int>(g.st.size()) && g.st[s].kind == 2) return true;
    }
    return false;
}

// The whole string is in the language: every byte keeps the match position alive and the last one accepts.
bool Gram_Matches(const LlmGrammar& g, const std::string& s) {
    std::vector<int> set, next;
    Gram_Start(g, &set);
    for (char c : s) {
        if (!Gram_Step(g, set, static_cast<uint8_t>(c), &next)) return false;
        set.swap(next);
    }
    return Gram_Accepting(g, set);
}

namespace {
// Continuation-passing builder for Gram_Compile: builds NFA states for a GNode, given a continuation state id.
struct GBuilder {
    std::vector<GState>& st;
    const GRules& rules;
    std::map<std::pair<std::string,int>,int> memo;
    std::set<std::string> active;
    std::string failure;

    GBuilder(std::vector<GState>& st_, const GRules& r) : st(st_), rules(r) {}

    // Build the NFA for node n with continuation `next`. Returns the entry state id, or -1 on failure.
    int build(const GNode& n, int next) {
        if (!failure.empty()) return -1;
        switch (n.kind) {
            case GNode::Lit: {
                // One kind-0 state per byte chained, last -> next; empty Lit returns next.
                if (n.text.empty()) return next;
                int first = static_cast<int>(st.size());
                for (size_t i = 0; i < n.text.size(); ++i) {
                    GState s;
                    s.kind = 0;
                    s.cls.set(static_cast<unsigned char>(n.text[i]));
                    s.a = (i + 1 < n.text.size()) ? first + static_cast<int>(i) + 1 : next;
                    st.push_back(s);
                }
                return first;
            }
            case GNode::Cls: {
                // One kind-0 state.
                GState s;
                s.kind = 0;
                s.cls = n.cls;
                s.a = next;
                int id = static_cast<int>(st.size());
                st.push_back(s);
                return id;
            }
            case GNode::Seq: {
                // Build kids last to first, each with the following kid's entry as next.
                int cur = next;
                for (int i = static_cast<int>(n.kids.size()) - 1; i >= 0; --i) {
                    cur = build(n.kids[i], cur);
                    if (cur < 0) return -1;
                }
                return cur;
            }
            case GNode::Alt: {
                // Kids built with the same next, joined by a chain of kind-1 states.
                // Chain: j[i].a = kid[i] entry, j[i].b = j[i+1]; last j.b = last kid entry.
                if (n.kids.size() == 1) return build(n.kids[0], next);
                std::vector<int> entries;
                for (const GNode& kid : n.kids) {
                    int e = build(kid, next);
                    if (e < 0) return -1;
                    entries.push_back(e);
                }
                // Create N-1 kind-1 join states forming the chain.
                int firstJoin = static_cast<int>(st.size());
                for (size_t i = 0; i + 1 < entries.size(); ++i) {
                    GState s;
                    s.kind = 1;
                    s.a = entries[i];
                    s.b = (i + 2 < entries.size()) ? firstJoin + static_cast<int>(i) + 1 : entries.back();
                    st.push_back(s);
                }
                return firstJoin;
            }
            case GNode::Rep: {
                int mn = n.min, mx = n.max;
                const GNode& body = n.kids[0];
                // Compute the continuation after the min mandatory copies.
                int afterMin = next;
                if (mx == -1) {
                    // Loop state L: kind 1, a = body built with next = L, b = next.
                    int L = static_cast<int>(st.size());
                    GState ls; ls.kind = 1; ls.a = -1; ls.b = next;
                    st.push_back(ls);
                    int bodyEntry = build(body, L);
                    if (bodyEntry < 0) return -1;
                    st[L].a = bodyEntry;
                    afterMin = L;
                } else if (mx > mn) {
                    // (max - mn) nested optionals built from last to first:
                    // kind-1 state {a = body built with next = following optional's entry (or next), b = next}.
                    int cont = next;
                    for (int i = mx - mn - 1; i >= 0; --i) {
                        int bodyEntry = build(body, cont);
                        if (bodyEntry < 0) return -1;
                        GState s;
                        s.kind = 1;
                        s.a = bodyEntry;
                        s.b = next;
                        int id = static_cast<int>(st.size());
                        st.push_back(s);
                        cont = id;
                    }
                    afterMin = cont;
                }
                // Build min copies in sequence (last to first).
                int cur = afterMin;
                for (int i = 0; i < mn; ++i) {
                    cur = build(body, cur);
                    if (cur < 0) return -1;
                }
                return cur;
            }
            case GNode::Range: {
                if (n.lo > n.hi) {
                    failure = "empty Range";
                    return -1;
                }
                GNode rangeNode = Gram_RangeNode(n.lo, n.hi);
                return build(rangeNode, next);
            }
            case GNode::Ref: {
                auto it = rules.rules.find(n.text);
                if (it == rules.rules.end()) {
                    failure = "undefined rule " + n.text;
                    return -1;
                }
                if (active.count(n.text)) {
                    failure = "recursive rule " + n.text;
                    return -1;
                }
                auto key = std::make_pair(n.text, next);
                auto mit = memo.find(key);
                if (mit != memo.end()) return mit->second;
                active.insert(n.text);
                int e = build(it->second, next);
                active.erase(n.text);
                if (e < 0) return -1;
                memo[key] = e;
                return e;
            }
            default:
                return -1;
        }
    }
};
} // namespace

// Compile rule `root` (non-recursive grammars only).
bool Gram_Compile(const GRules& r, const std::string& root, LlmGrammar* out, std::string* err) {
    if (err) err->clear();
    out->st.clear();
    out->start = -1;

    // State 0 is the accept state (kind 2).
    GState accept;
    accept.kind = 2;
    out->st.push_back(accept);

    GBuilder builder(out->st, r);

    // Check if root exists.
    auto it = r.rules.find(root);
    if (it == r.rules.end()) {
        builder.failure = "undefined rule " + root;
    } else {
        builder.active.insert(root);
        int entry = builder.build(it->second, 0);
        builder.active.erase(root);
        if (entry >= 0) {
            out->start = entry;
        }
    }

    // Check size limit.
    if (out->st.size() > 400000) {
        builder.failure = "grammar too large";
    }

    if (!builder.failure.empty()) {
        if (err) *err = builder.failure;
        out->st.clear();
        out->start = -1;
        return false;
    }

    return true;
}

bool Gram_CompileText(const std::string& text, const std::string& root, LlmGrammar* out, std::string* err) {
    GRules rules;
    std::string parseErr;
    if (err) err->clear();
    if (!Gram_Parse(text, &rules, &parseErr)) {
        if (err) *err = parseErr;
        return false;
    }
    return Gram_Compile(rules, root, out, err);
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3121, step 6): grammar parsing ----
#include <gtest/gtest.h>

TEST(LlmGrammarParse, BasicAltAndSeq) {
    std::string input = "root ::= \"ab\" x | \"c\"\nx ::= (\"y\" \"z\")";
    GRules rules; std::string err;
    ASSERT_TRUE(Gram_Parse(input, &rules, &err)) << err;
    ASSERT_EQ(rules.rules.size(), 2u);
    ASSERT_EQ(rules.rules["root"].kind, GNode::Alt);
    ASSERT_EQ(rules.rules["root"].kids.size(), 2u);
    ASSERT_EQ(rules.rules["root"].kids[0].kind, GNode::Seq);
    ASSERT_EQ(rules.rules["root"].kids[0].kids.size(), 2u);
    ASSERT_EQ(rules.rules["root"].kids[0].kids[0].kind, GNode::Lit);
    ASSERT_EQ(rules.rules["root"].kids[0].kids[0].text, "ab");
    ASSERT_EQ(rules.rules["root"].kids[0].kids[1].kind, GNode::Ref);
    ASSERT_EQ(rules.rules["root"].kids[0].kids[1].text, "x");
    ASSERT_EQ(rules.rules["root"].kids[1].kind, GNode::Lit);
    ASSERT_EQ(rules.rules["root"].kids[1].text, "c");
    ASSERT_EQ(rules.rules["x"].kind, GNode::Seq);
    ASSERT_EQ(rules.rules["x"].kids.size(), 2u);
    ASSERT_EQ(rules.rules["x"].kids[0].kind, GNode::Lit);
    ASSERT_EQ(rules.rules["x"].kids[0].text, "y");
    ASSERT_EQ(rules.rules["x"].kids[1].kind, GNode::Lit);
    ASSERT_EQ(rules.rules["x"].kids[1].text, "z");
}

TEST(LlmGrammarParse, CommentAndContinuation) {
    std::string input = "# c\nr ::= \"a\" # tail\n   | \"b\"\n";
    GRules rules; std::string err;
    ASSERT_TRUE(Gram_Parse(input, &rules, &err)) << err;
    ASSERT_EQ(rules.rules.size(), 1u);
    ASSERT_EQ(rules.rules["r"].kind, GNode::Alt);
    ASSERT_EQ(rules.rules["r"].kids.size(), 2u);
    ASSERT_EQ(rules.rules["r"].kids[0].kind, GNode::Lit);
    ASSERT_EQ(rules.rules["r"].kids[0].text, "a");
    ASSERT_EQ(rules.rules["r"].kids[1].kind, GNode::Lit);
    ASSERT_EQ(rules.rules["r"].kids[1].text, "b");
}

TEST(LlmGrammarParse, EscapesAndEmpty) {
    std::string input1 = "r ::= \"a\\n\\\"\\\\\"";
    GRules rules1; std::string err1;
    ASSERT_TRUE(Gram_Parse(input1, &rules1, &err1)) << err1;
    ASSERT_EQ(rules1.rules["r"].kind, GNode::Lit);
    ASSERT_EQ(rules1.rules["r"].text, "a\n\"\\");
    
    std::string input2 = "r ::= \"\"";
    GRules rules2; std::string err2;
    ASSERT_TRUE(Gram_Parse(input2, &rules2, &err2)) << err2;
    ASSERT_EQ(rules2.rules["r"].kind, GNode::Lit);
    ASSERT_EQ(rules2.rules["r"].text, "");
}

TEST(LlmGrammarParse, ErrorCases) {
    GRules rules; std::string err;
    
    rules = GRules(); err.clear();
    ASSERT_FALSE(Gram_Parse("r ::= \"a\"\nr ::= \"b\"", &rules, &err));
    ASSERT_EQ(err.substr(0, 5), "line ");
    
    rules = GRules(); err.clear();
    ASSERT_FALSE(Gram_Parse("r ::= \"a", &rules, &err));
    ASSERT_EQ(err.substr(0, 5), "line ");
    
    rules = GRules(); err.clear();
    ASSERT_FALSE(Gram_Parse("r ::=", &rules, &err));
    ASSERT_EQ(err.substr(0, 5), "line ");
    
    rules = GRules(); err.clear();
    ASSERT_FALSE(Gram_Parse("r ::= (\"a\"", &rules, &err));
    ASSERT_EQ(err.substr(0, 5), "line ");
    
    rules = GRules(); err.clear();
    ASSERT_FALSE(Gram_Parse("r ::= \"a\")", &rules, &err));
    ASSERT_EQ(err.substr(0, 5), "line ");
    
    rules = GRules(); err.clear();
    ASSERT_FALSE(Gram_Parse("r ::= \"\\q\"", &rules, &err));
    ASSERT_EQ(err.substr(0, 5), "line ");
    
    rules = GRules(); err.clear();
    ASSERT_FALSE(Gram_Parse("a ::= \"x\"\nb ::= \"y\"\nc ::= \"z", &rules, &err));
    ASSERT_EQ(err, "line 3: unterminated literal");
}

TEST(LlmGrammarSuffix, StarRepetition) {
    std::string input = "r ::= \"a\"*";
    GRules rules; std::string err;
    ASSERT_TRUE(Gram_Parse(input, &rules, &err)) << err;
    ASSERT_EQ(rules.rules["r"].kind, GNode::Rep);
    ASSERT_EQ(rules.rules["r"].min, 0);
    ASSERT_EQ(rules.rules["r"].max, -1);
    ASSERT_EQ(rules.rules["r"].kids.size(), 1u);
    ASSERT_EQ(rules.rules["r"].kids[0].kind, GNode::Lit);
    ASSERT_EQ(rules.rules["r"].kids[0].text, "a");
}

TEST(LlmGrammarSuffix, PlusRepetition) {
    std::string input = "r ::= (\"a\" \"b\")+";
    GRules rules; std::string err;
    ASSERT_TRUE(Gram_Parse(input, &rules, &err)) << err;
    ASSERT_EQ(rules.rules["r"].kind, GNode::Rep);
    ASSERT_EQ(rules.rules["r"].min, 1);
    ASSERT_EQ(rules.rules["r"].max, -1);
    ASSERT_EQ(rules.rules["r"].kids.size(), 1u);
    ASSERT_EQ(rules.rules["r"].kids[0].kind, GNode::Seq);
    ASSERT_EQ(rules.rules["r"].kids[0].kids.size(), 2u);
}

TEST(LlmGrammarSuffix, QuestionRepetition) {
    std::string input = "r ::= x?";
    GRules rules; std::string err;
    ASSERT_TRUE(Gram_Parse(input, &rules, &err)) << err;
    ASSERT_EQ(rules.rules["r"].kind, GNode::Rep);
    ASSERT_EQ(rules.rules["r"].min, 0);
    ASSERT_EQ(rules.rules["r"].max, 1);
    ASSERT_EQ(rules.rules["r"].kids.size(), 1u);
    ASSERT_EQ(rules.rules["r"].kids[0].kind, GNode::Ref);
    ASSERT_EQ(rules.rules["r"].kids[0].text, "x");
}

TEST(LlmGrammarSuffix, ExactCountRepetition) {
    std::string input = "r ::= \"a\"{3}";
    GRules rules; std::string err;
    ASSERT_TRUE(Gram_Parse(input, &rules, &err)) << err;
    ASSERT_EQ(rules.rules["r"].kind, GNode::Rep);
    ASSERT_EQ(rules.rules["r"].min, 3);
    ASSERT_EQ(rules.rules["r"].max, 3);
    ASSERT_EQ(rules.rules["r"].kids.size(), 1u);
    ASSERT_EQ(rules.rules["r"].kids[0].kind, GNode::Lit);
    ASSERT_EQ(rules.rules["r"].kids[0].text, "a");
}

TEST(LlmGrammarSuffix, RangeRepetition) {
    std::string input = "r ::= \"a\" {2,5} \"b\"";
    GRules rules; std::string err;
    ASSERT_TRUE(Gram_Parse(input, &rules, &err)) << err;
    ASSERT_EQ(rules.rules["r"].kind, GNode::Seq);
    ASSERT_EQ(rules.rules["r"].kids.size(), 2u);
    ASSERT_EQ(rules.rules["r"].kids[0].kind, GNode::Rep);
    ASSERT_EQ(rules.rules["r"].kids[0].min, 2);
    ASSERT_EQ(rules.rules["r"].kids[0].max, 5);
    ASSERT_EQ(rules.rules["r"].kids[1].kind, GNode::Lit);
    ASSERT_EQ(rules.rules["r"].kids[1].text, "b");
}

TEST(LlmGrammarSuffix, OpenEndedRangeRepetition) {
    std::string input = "r ::= \"a\"{2,}";
    GRules rules; std::string err;
    ASSERT_TRUE(Gram_Parse(input, &rules, &err)) << err;
    ASSERT_EQ(rules.rules["r"].kind, GNode::Rep);
    ASSERT_EQ(rules.rules["r"].min, 2);
    ASSERT_EQ(rules.rules["r"].max, -1);
    ASSERT_EQ(rules.rules["r"].kids.size(), 1u);
    ASSERT_EQ(rules.rules["r"].kids[0].kind, GNode::Lit);
    ASSERT_EQ(rules.rules["r"].kids[0].text, "a");
}

TEST(LlmGrammarSuffix, InvalidRepeatCounts) {
    GRules rules; std::string err;
    
    // m > n
    rules = GRules(); err.clear();
    ASSERT_FALSE(Gram_Parse("r ::= \"a\"{5,2}", &rules, &err));
    
    // count > 1000
    rules = GRules(); err.clear();
    ASSERT_FALSE(Gram_Parse("r ::= \"a\"{1001}", &rules, &err));
    
    // non-numeric count
    rules = GRules(); err.clear();
    ASSERT_FALSE(Gram_Parse("r ::= \"a\"{x}", &rules, &err));
}

TEST(LlmGrammarSuffix, SuffixAtStartOfAtomIsUnsupported) {
    GRules rules; std::string err;
    ASSERT_FALSE(Gram_Parse("r ::= *", &rules, &err));
}

// ---- Unit tests: character classes, \xHH escapes, decimal ranges ----

TEST(LlmGrammarClass, BasicClass) {
    GRules rules; std::string err;
    ASSERT_TRUE(Gram_Parse("r ::= [a-c]", &rules, &err)) << err;
    ASSERT_EQ(rules.rules["r"].kind, GNode::Cls);
    ASSERT_TRUE(rules.rules["r"].cls.test('a'));
    ASSERT_TRUE(rules.rules["r"].cls.test('b'));
    ASSERT_TRUE(rules.rules["r"].cls.test('c'));
    ASSERT_FALSE(rules.rules["r"].cls.test('d'));
}

TEST(LlmGrammarClass, NegatedClass) {
    GRules rules; std::string err;
    ASSERT_TRUE(Gram_Parse("r ::= [^\\]a-c]", &rules, &err)) << err;
    ASSERT_EQ(rules.rules["r"].kind, GNode::Cls);
    // Should exclude ']', 'a', 'b', 'c'
    ASSERT_FALSE(rules.rules["r"].cls.test(']'));
    ASSERT_FALSE(rules.rules["r"].cls.test('a'));
    ASSERT_FALSE(rules.rules["r"].cls.test('b'));
    ASSERT_FALSE(rules.rules["r"].cls.test('c'));
    // Should include 'd' and '\n'
    ASSERT_TRUE(rules.rules["r"].cls.test('d'));
    ASSERT_TRUE(rules.rules["r"].cls.test('\n'));
}

TEST(LlmGrammarClass, ClassWithHexEscape) {
    GRules rules; std::string err;
    ASSERT_TRUE(Gram_Parse("r ::= [!#-\\x5b]", &rules, &err)) << err;
    ASSERT_EQ(rules.rules["r"].kind, GNode::Cls);
    ASSERT_TRUE(rules.rules["r"].cls.test('!'));
    ASSERT_TRUE(rules.rules["r"].cls.test('#'));
    ASSERT_TRUE(rules.rules["r"].cls.test('Z'));
    ASSERT_TRUE(rules.rules["r"].cls.test('['));  // 0x5b = '['
    ASSERT_FALSE(rules.rules["r"].cls.test('"'));
    ASSERT_FALSE(rules.rules["r"].cls.test(' '));
}

TEST(LlmGrammarClass, HexEscapeInLiteral) {
    GRules rules; std::string err;
    ASSERT_TRUE(Gram_Parse("r ::= \"\\x41\\n\"", &rules, &err)) << err;
    ASSERT_EQ(rules.rules["r"].kind, GNode::Lit);
    ASSERT_EQ(rules.rules["r"].text, "A\n");
}

TEST(LlmGrammarClass, DecimalRange) {
    GRules rules; std::string err;
    ASSERT_TRUE(Gram_Parse("r ::= <5-120>", &rules, &err)) << err;
    ASSERT_EQ(rules.rules["r"].kind, GNode::Range);
    ASSERT_EQ(rules.rules["r"].lo, 5);
    ASSERT_EQ(rules.rules["r"].hi, 120);
}

TEST(LlmGrammarClass, ClassWithRepeat) {
    GRules rules; std::string err;
    ASSERT_TRUE(Gram_Parse("r ::= [0-9]{2}", &rules, &err)) << err;
    ASSERT_EQ(rules.rules["r"].kind, GNode::Rep);
    ASSERT_EQ(rules.rules["r"].min, 2);
    ASSERT_EQ(rules.rules["r"].max, 2);
    ASSERT_EQ(rules.rules["r"].kids.size(), 1u);
    ASSERT_EQ(rules.rules["r"].kids[0].kind, GNode::Cls);
}

TEST(LlmGrammarClass, ClassErrors) {
    GRules rules; std::string err;
    
    // Bad range: z-a
    rules = GRules(); err.clear();
    ASSERT_FALSE(Gram_Parse("r ::= [z-a]", &rules, &err));
    
    // Empty class
    rules = GRules(); err.clear();
    ASSERT_FALSE(Gram_Parse("r ::= []", &rules, &err));
    
    // Bad range: 9-3
    rules = GRules(); err.clear();
    ASSERT_FALSE(Gram_Parse("r ::= <9-3>", &rules, &err));
    
    // Too many digits: 1-1234567890
    rules = GRules(); err.clear();
    ASSERT_FALSE(Gram_Parse("r ::= <1-1234567890>", &rules, &err));
    
    // Bad hex escape
    rules = GRules(); err.clear();
    ASSERT_FALSE(Gram_Parse("r ::= \"\\xZ1\"", &rules, &err));
}

// ---- Unit tests: Gram_RangeNode (decimal integer ranges) ----

namespace {
// Test-only matcher: the set of end positions reachable from one start position in s.
std::vector<size_t> RangeReach(const GNode& n, const std::string& s, size_t pos) {
    std::vector<size_t> out;
    switch (n.kind) {
        case GNode::Lit:
            if (s.compare(pos, n.text.size(), n.text) == 0) out.push_back(pos + n.text.size());
            break;
        case GNode::Cls:
            if (pos < s.size() && n.cls.test(static_cast<unsigned char>(s[pos]))) out.push_back(pos + 1);
            break;
        case GNode::Seq: {
            std::vector<size_t> cur = {pos};
            for (const GNode& kid : n.kids) {
                std::vector<size_t> next;
                for (size_t p : cur)
                    for (size_t q : RangeReach(kid, s, p)) next.push_back(q);
                cur.swap(next);
            }
            out = cur;
            break;
        }
        case GNode::Alt:
            for (const GNode& kid : n.kids)
                for (size_t q : RangeReach(kid, s, pos)) out.push_back(q);
            break;
        case GNode::Rep: {
            // Expand the bounded repetition by hand (max is always finite here).
            std::vector<std::vector<size_t>> level = {{pos}};  // level[k]: end positions after k copies
            for (int k = 1; k <= n.max; ++k) {
                std::vector<size_t> next;
                for (size_t p : level[k - 1])
                    for (size_t q : RangeReach(n.kids[0], s, p)) next.push_back(q);
                level.push_back(next);
            }
            for (int k = n.min; k <= n.max; ++k)
                for (size_t q : level[k]) out.push_back(q);
            break;
        }
        default: break;  // Ref, Range: never built by Gram_RangeNode
    }
    return out;
}
} // namespace

static bool Match(const GNode& n, const std::string& s) {
    for (size_t p : RangeReach(n, s, 0))
        if (p == s.size()) return true;
    return false;
}

TEST(LlmGrammarRange, MatchesExactlyTheRange) {
    const long long ranges[][2] = {{0, 0}, {0, 9}, {5, 120}, {99, 134}, {1, 32}, {1, 3650}, {0, 100}, {148, 229}};
    for (const auto& r : ranges) {
        GNode n = Gram_RangeNode(r[0], r[1]);
        for (long long v = 0; v <= 4000; ++v) {
            std::string text = std::to_string(v);
            bool want = (v >= r[0] && v <= r[1]);
            ASSERT_EQ(Match(n, text), want) << "range <" << r[0] << "-" << r[1] << "> text " << text;
        }
    }
}

TEST(LlmGrammarRange, NeverMatchesBadStrings) {
    const char* bad[] = {"", "007", "00", "-1", "1x"};
    const long long ranges[][2] = {{0, 0}, {0, 9}, {5, 120}, {99, 134}, {1, 32}, {1, 3650}, {0, 100}, {148, 229}};
    for (const auto& r : ranges) {
        GNode n = Gram_RangeNode(r[0], r[1]);
        for (const char* text : bad)
            ASSERT_FALSE(Match(n, text)) << "range <" << r[0] << "-" << r[1] << "> text " << text;
    }
}

// ---- Unit tests: the byte NFA (Gram_Start / Gram_Step / Gram_Accepting / Gram_Matches) ----

// The two-byte language `ab`: st0 -a-> st1 -b-> st2 (accept), start st0.
LlmGrammar Gram_Ab() {
    LlmGrammar g;
    GState s0; s0.kind = 0; s0.cls.set('a'); s0.a = 1;
    GState s1; s1.kind = 0; s1.cls.set('b'); s1.a = 2;
    GState s2; s2.kind = 2;
    g.st.push_back(s0); g.st.push_back(s1); g.st.push_back(s2);
    g.start = 0;
    return g;
}

// The language `x*`: st0 -eps-> st1 and st2 (accept), st1 -x-> st0, start st0.
LlmGrammar Gram_XStar() {
    LlmGrammar g;
    GState s0; s0.kind = 1; s0.a = 1; s0.b = 2;
    GState s1; s1.kind = 0; s1.cls.set('x'); s1.a = 0;
    GState s2; s2.kind = 2;
    g.st.push_back(s0); g.st.push_back(s1); g.st.push_back(s2);
    g.start = 0;
    return g;
}

TEST(LlmGrammarStep, AbLanguage) {
    LlmGrammar g = Gram_Ab();
    std::vector<int> set;
    Gram_Start(g, &set);
    ASSERT_EQ(set, (std::vector<int>{0}));
    ASSERT_TRUE(Gram_Matches(g, "ab"));
    ASSERT_FALSE(Gram_Matches(g, "a"));
    ASSERT_FALSE(Gram_Matches(g, "b"));
    ASSERT_FALSE(Gram_Matches(g, "abb"));
    ASSERT_FALSE(Gram_Matches(g, ""));
}

TEST(LlmGrammarStep, StepRejectsTheWrongByte) {
    LlmGrammar g = Gram_Ab();
    std::vector<int> set, out;
    Gram_Start(g, &set);
    ASSERT_FALSE(Gram_Step(g, set, 'b', &out));
    ASSERT_TRUE(out.empty());
    ASSERT_FALSE(Gram_Accepting(g, set));
}

TEST(LlmGrammarStep, StarLanguage) {
    LlmGrammar g = Gram_XStar();
    std::vector<int> set;
    Gram_Start(g, &set);
    ASSERT_EQ(set, (std::vector<int>{1, 2}));
    ASSERT_TRUE(Gram_Accepting(g, set));
    ASSERT_TRUE(Gram_Matches(g, ""));
    ASSERT_TRUE(Gram_Matches(g, "x"));
    ASSERT_TRUE(Gram_Matches(g, "xxx"));
    ASSERT_FALSE(Gram_Matches(g, "xy"));
}

// ---- Unit tests: Gram_CompileText + Gram_Matches (LlmGrammarCompile) ----

TEST(LlmGrammarCompile, AltAndLit) {
    LlmGrammar g; std::string err;
    ASSERT_TRUE(Gram_CompileText("root ::= \"ab\" | \"ac\"", "root", &g, &err)) << err;
    ASSERT_TRUE(Gram_Matches(g, "ab"));
    ASSERT_TRUE(Gram_Matches(g, "ac"));
    ASSERT_FALSE(Gram_Matches(g, "a"));
    ASSERT_FALSE(Gram_Matches(g, "abc"));
    ASSERT_FALSE(Gram_Matches(g, ""));
    ASSERT_FALSE(Gram_Matches(g, "ad"));
}

TEST(LlmGrammarCompile, RangeRepetition) {
    LlmGrammar g; std::string err;
    ASSERT_TRUE(Gram_CompileText("root ::= [a-c]{2,3} \"!\"?", "root", &g, &err)) << err;
    ASSERT_TRUE(Gram_Matches(g, "ab"));
    ASSERT_TRUE(Gram_Matches(g, "abc"));
    ASSERT_TRUE(Gram_Matches(g, "ab!"));
    ASSERT_TRUE(Gram_Matches(g, "abc!"));
    ASSERT_FALSE(Gram_Matches(g, "a"));
    ASSERT_FALSE(Gram_Matches(g, "abcd"));
    ASSERT_FALSE(Gram_Matches(g, "a!"));
}

TEST(LlmGrammarCompile, DecimalRange) {
    LlmGrammar g; std::string err;
    ASSERT_TRUE(Gram_CompileText("root ::= \"n=\" <1-32> \";\"", "root", &g, &err)) << err;
    ASSERT_TRUE(Gram_Matches(g, "n=1;"));
    ASSERT_TRUE(Gram_Matches(g, "n=32;"));
    ASSERT_FALSE(Gram_Matches(g, "n=0;"));
    ASSERT_FALSE(Gram_Matches(g, "n=33;"));
    ASSERT_FALSE(Gram_Matches(g, "n=01;"));
}

TEST(LlmGrammarCompile, RecursiveRule) {
    LlmGrammar g; std::string err;
    ASSERT_FALSE(Gram_CompileText("a ::= \"x\" a | \"y\"", "a", &g, &err));
    ASSERT_NE(err.find("recursive"), std::string::npos) << err;
}

TEST(LlmGrammarCompile, UndefinedRule) {
    LlmGrammar g; std::string err;
    ASSERT_FALSE(Gram_CompileText("root ::= missing", "root", &g, &err));
    ASSERT_NE(err.find("undefined"), std::string::npos) << err;
}

TEST(LlmGrammarCompile, MultipleRules) {
    LlmGrammar g; std::string err;
    ASSERT_TRUE(Gram_CompileText("root ::= tail | \"z\" tail\ntail ::= \"q\"+", "root", &g, &err)) << err;
    ASSERT_TRUE(Gram_Matches(g, "qq"));
    ASSERT_TRUE(Gram_Matches(g, "zq"));
    ASSERT_FALSE(Gram_Matches(g, "z"));
}

TEST(LlmGrammarCompile, StarRepetition) {
    LlmGrammar g; std::string err;
    ASSERT_TRUE(Gram_CompileText("root ::= (\"ab\")*", "root", &g, &err)) << err;
    ASSERT_TRUE(Gram_Matches(g, ""));
    ASSERT_TRUE(Gram_Matches(g, "abab"));
    ASSERT_FALSE(Gram_Matches(g, "aba"));
}

TEST(LlmGrammarCompile, SharedSubexpression) {
    LlmGrammar g; std::string err;
    ASSERT_TRUE(Gram_CompileText("root ::= p p\np ::= \"k\" | \"m\"", "root", &g, &err)) << err;
    ASSERT_TRUE(Gram_Matches(g, "kk"));
    ASSERT_TRUE(Gram_Matches(g, "km"));
    ASSERT_TRUE(Gram_Matches(g, "mk"));
    ASSERT_TRUE(Gram_Matches(g, "mm"));
    ASSERT_FALSE(Gram_Matches(g, "k"));
}

#endif // RAYLIBGAME_UNIT_TESTS
