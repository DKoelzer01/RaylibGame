#include "llm/llm_tokenizer.h"
#include <queue>
#include <list>

namespace {

// BPE node in a doubly linked list for merge tracking. idx is the node's position in the piece (ties between equal
// ranks go to the smaller idx: leftmost first, like llama.cpp; a pointer comparison would not guarantee that).
struct BpeNode {
    std::string text;
    BpeNode* prev;
    BpeNode* next;
    size_t idx;
    BpeNode(std::string t, size_t i) : text(std::move(t)), prev(nullptr), next(nullptr), idx(i) {}
};

// Bigram for priority queue ordering.
struct Bigram {
    uint32_t rank;
    BpeNode* left;
    BpeNode* right;
    size_t combinedLength;

    bool operator>(const Bigram& o) const {
        if (rank != o.rank) return rank > o.rank;
        return left->idx > o.left->idx;
    }
};

}   // namespace

static void Tok_EncodePlainSegment(const LlmTokenizer& t, const std::string& segment, std::vector<int32_t>* ids) {
    if (segment.empty()) return;
    
    // Pre-split into pieces.
    std::vector<std::pair<size_t, size_t>> pieces;
    Tok_PreSplit(segment, t.marks, &pieces, t.digitGroups);
    
    for (auto& piece : pieces) {
        size_t start = piece.first;
        size_t end = piece.second;
        if (start >= end) continue;
        
        // Build byte-level symbols as UTF-8 strings of their code points.
        std::list<BpeNode> nodes;
        std::vector<BpeNode*> nodePtrs;
        
        for (size_t i = start; i < end; ++i) {
            uint8_t byte = static_cast<uint8_t>(segment[i]);
            uint32_t cp = Tok_ByteToCp(byte);
            std::string sym;
            Tok_AppendUtf8(&sym, cp);
            nodes.push_back(BpeNode(sym, i - start));
            nodePtrs.push_back(&nodes.back());
        }
        
        // Link nodes.
        for (size_t i = 0; i < nodePtrs.size(); ++i) {
            if (i > 0) nodePtrs[i]->prev = nodePtrs[i - 1];
            if (i + 1 < nodePtrs.size()) nodePtrs[i]->next = nodePtrs[i + 1];
        }
        
        // Priority queue of bigrams, lowest rank first.
        std::priority_queue<Bigram, std::vector<Bigram>, std::greater<Bigram>> pq;
        
        auto tryPush = [&](BpeNode* l, BpeNode* r) {
            if (!l || !r || l->text.empty() || r->text.empty()) return;
            std::string key = l->text + " " + r->text;
            auto it = t.rankOf.find(key);
            if (it != t.rankOf.end()) {
                pq.push({it->second, l, r, l->text.size() + r->text.size()});
            }
        };
        
        // Initial bigrams for adjacent pairs.
        for (size_t i = 0; i + 1 < nodePtrs.size(); ++i) {
            tryPush(nodePtrs[i], nodePtrs[i + 1]);
        }
        
        // Merge loop.
        while (!pq.empty()) {
            Bigram b = pq.top();
            pq.pop();
            
            // Skip if either node was merged away or texts changed.
            if (b.left->text.empty() || b.right->text.empty()) continue;
            if (b.combinedLength != b.left->text.size() + b.right->text.size()) continue;
            
            // Merge: append right to left, clear right.
            b.left->text += b.right->text;
            b.right->text.clear();
            
            // Relink: remove right from list.
            if (b.right->prev) b.right->prev->next = b.right->next;
            if (b.right->next) b.right->next->prev = b.right->prev;
            
            // Push new bigrams for (prev, left) and (left, next).
            tryPush(b.left->prev, b.left);
            tryPush(b.left, b.left->next);
        }
        
        // Emit tokens for live nodes.
        for (BpeNode* n = nodes.begin().operator->(); n != nullptr; n = n->next) {
            if (n->text.empty()) continue;
            
            auto it = t.idOf.find(n->text);
            if (it != t.idOf.end()) {
                ids->push_back(it->second);
            } else {
                // Decode code points and emit byte tokens.
                size_t pos = 0;
                uint32_t cp;
                while (Tok_NextCp(n->text, &pos, &cp)) {
                    int b = Tok_CpToByte(cp);
                    if (b >= 0 && t.byteId[b] >= 0) {
                        ids->push_back(t.byteId[b]);
                    }
                }
            }
        }
    }
}

void Tok_Encode(const LlmTokenizer& t, const std::string& text, bool parseSpecial, std::vector<int32_t>* ids) {
    std::string s = Tok_SanitizeUtf8(text);
    
    if (parseSpecial) {
        // Scan left to right, cutting out special tokens.
        size_t i = 0;
        size_t segStart = 0;
        
        while (i < s.size()) {
            bool matched = false;
            
            // Quick-reject and match against specials.
            for (int32_t id : t.specials) {
                if (id < 0 || id >= static_cast<int32_t>(t.raw.size())) continue;
                const std::string& raw = t.raw[id];
                if (raw.empty()) continue;
                if (s[i] != raw[0]) continue;
                
                if (s.compare(i, raw.size(), raw) == 0) {
                    // Encode pending segment, push special, advance.
                    Tok_EncodePlainSegment(t, s.substr(segStart, i - segStart), ids);
                    ids->push_back(id);
                    i += raw.size();
                    segStart = i;
                    matched = true;
                    break;
                }
            }
            
            if (!matched) i++;
        }
        
        // Encode last segment.
        if (segStart < s.size()) {
            Tok_EncodePlainSegment(t, s.substr(segStart), ids);
        }
    } else {
        // All of s is one plain segment.
        Tok_EncodePlainSegment(t, s, ids);
    }
}

std::string Tok_TokenBytes(const LlmTokenizer& t, int32_t id) {
    if (id >= 0 && id < static_cast<int32_t>(t.raw.size())) return t.raw[id];
    return "";
}

std::string Tok_Decode(const LlmTokenizer& t, const std::vector<int32_t>& ids) {
    std::string result;
    for (int32_t id : ids) result += Tok_TokenBytes(t, id);
    return result;
}

std::string Tok_StreamPush(const LlmTokenizer& t, TokStream* s, int32_t id) {
    s->pending += Tok_TokenBytes(t, id);
    size_t n = s->pending.size();
    size_t cut = n;
    // Search backwards over at most the last 3 bytes for a lead byte (>= 0xC0).
    size_t limit = (n >= 3) ? n - 3 : 0;
    for (size_t i = n; i > limit; --i) {
        uint8_t b = static_cast<uint8_t>(s->pending[i - 1]);
        if (b < 0x80) break;
        if (b >= 0xC0) {
            int len;
            if (b >= 0xF0 && b <= 0xF7) len = 4;
            else if (b >= 0xE0 && b <= 0xEF) len = 3;
            else len = 2;
            if (n - (i - 1) < static_cast<size_t>(len)) {
                cut = i - 1;
            }
            break;
        }
    }
    std::string out = s->pending.substr(0, cut);
    s->pending = s->pending.substr(cut);
    return out;
}

std::string Tok_StreamFlush(TokStream* s) {
    if (s->pending.empty()) return "";
    s->pending.clear();
    return "\xEF\xBF\xBD";
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

static LlmTokenizer Tok_Fixture() {
    std::vector<std::string> tokens, merges;
    std::vector<uint8_t> types;
    Tok_FixtureParts(&tokens, &merges, &types);
    LlmTokenizer t;
    std::string err;
    if (!Tok_FromParts(tokens, merges, types, "qwen2", -1, 510, 508, &t, &err)) {
        // Should not happen in tests.
    }
    return t;
}

TEST(TokBpe, Encode) {
    LlmTokenizer t = Tok_Fixture();
    std::vector<int32_t> ids;
    
    ids.clear();
    Tok_Encode(t, "hello world", false, &ids);
    EXPECT_EQ(ids, (std::vector<int32_t>{259, 264}));
    
    ids.clear();
    Tok_Encode(t, "hello", false, &ids);
    EXPECT_EQ(ids, (std::vector<int32_t>{259}));
    
    ids.clear();
    Tok_Encode(t, "hellohello", false, &ids);
    EXPECT_EQ(ids, (std::vector<int32_t>{259, 259}));
    
    ids.clear();
    Tok_Encode(t, "going", false, &ids);
    EXPECT_EQ(ids, (std::vector<int32_t>{103, 111, 266}));
    
    ids.clear();
    Tok_Encode(t, "\xC3\xA9", false, &ids);
    EXPECT_EQ(ids, (std::vector<int32_t>{267}));
    
    ids.clear();
    Tok_Encode(t, "a t", false, &ids);
    EXPECT_EQ(ids, (std::vector<int32_t>{97, 268}));
    
    ids.clear();
    Tok_Encode(t, "\xF0\x9F\x98\x80", false, &ids);
    EXPECT_EQ(ids, (std::vector<int32_t>{240, 159, 152, 128}));
    
    ids.clear();
    Tok_Encode(t, "\n", false, &ids);
    EXPECT_EQ(ids, (std::vector<int32_t>{10}));
    
    ids.clear();
    Tok_Encode(t, " ", false, &ids);
    EXPECT_EQ(ids, (std::vector<int32_t>{32}));
    
    ids.clear();
    Tok_Encode(t, "", false, &ids);
    EXPECT_EQ(ids, (std::vector<int32_t>{}));
    
    ids.clear();
    Tok_Encode(t, "a\xFF", false, &ids);
    EXPECT_EQ(ids, (std::vector<int32_t>{97, 239, 191, 189}));
}

TEST(TokBpe, Special) {
    LlmTokenizer t = Tok_Fixture();
    std::vector<int32_t> ids;
    
    ids.clear();
    Tok_Encode(t, "<|im_start|>hello<|im_end|>", true, &ids);
    EXPECT_EQ(ids, (std::vector<int32_t>{509, 259, 510}));
    
    ids.clear();
    Tok_Encode(t, "<|im_start|>hello<|im_end|>", false, &ids);
    for (int32_t id : ids) {
        EXPECT_LT(id, 508);
    }
    
    ids.clear();
    Tok_Encode(t, "<|im_start|>", true, &ids);
    EXPECT_EQ(ids, (std::vector<int32_t>{509}));
    
    ids.clear();
    Tok_Encode(t, "x<|endoftext|>", true, &ids);
    EXPECT_EQ(ids, (std::vector<int32_t>{120, 508}));
}

TEST(TokBpe, Long) {
    LlmTokenizer t = Tok_Fixture();
    std::string big(200000, 'a');
    std::vector<int32_t> ids;
    Tok_Encode(t, big, false, &ids);
    EXPECT_EQ(ids.size(), 200000u);
}

TEST(TokBpe, Decode) {
    LlmTokenizer t = Tok_Fixture();

    // Out-of-range ids yield empty.
    EXPECT_EQ(Tok_TokenBytes(t, 9999), "");
    EXPECT_EQ(Tok_TokenBytes(t, -1), "");

    // Known token: 264 == " world".
    EXPECT_EQ(Tok_TokenBytes(t, 264), " world");

    // Round-trip: encode then decode must recover the original string.
    const char* testStrings[] = {
        "Hello, world! How are you?",
        "\xE4\xB8\x96\xE7\x95\x8C",
        "\xF0\x9F\x98\x80\xF0\x9F\x98\x81\xF0\x9F\x98\x82",
        "int main() { return 0; }",
        "1234567890",
        "                                        ",
        "\t\t\r\n\r\n",
        "\xC3\xA9\xC3\xA8\xC3\xAA\xC3\xAB",
        "don't it's you're",
        "Hello \xE4\xB8\x96\xE7\x95\x8C \xF0\x9F\x98\x80 test",
    };
    for (const char* s : testStrings) {
        std::vector<int32_t> ids;
        std::string input(s);
        Tok_Encode(t, input, false, &ids);
        EXPECT_EQ(Tok_Decode(t, ids), input) << "Round-trip failed for: " << input;
    }

    // Invalid byte 0xFF: encode sanitizes to U+FFFD, decode recovers that.
    {
        std::vector<int32_t> ids;
        Tok_Encode(t, "a\xFF", false, &ids);
        EXPECT_EQ(Tok_Decode(t, ids), "a\xEF\xBF\xBD");
    }
}

TEST(TokBpe, Stream) {
    LlmTokenizer t = Tok_Fixture();

    // 2-byte sequence: 0xC3 then 0xA9 -> "é"
    {
        TokStream s;
        EXPECT_EQ(Tok_StreamPush(t, &s, 0xC3), "");
        EXPECT_EQ(Tok_StreamPush(t, &s, 0xA9), "\xC3\xA9");
    }

    // 4-byte emoji: F0 9F 98 80 pushed one by one.
    {
        TokStream s;
        EXPECT_EQ(Tok_StreamPush(t, &s, 0xF0), "");
        EXPECT_EQ(Tok_StreamPush(t, &s, 0x9F), "");
        EXPECT_EQ(Tok_StreamPush(t, &s, 0x98), "");
        EXPECT_EQ(Tok_StreamPush(t, &s, 0x80), "\xF0\x9F\x98\x80");
    }

    // Incomplete sequence flushed as U+FFFD.
    {
        TokStream s;
        Tok_StreamPush(t, &s, 0xF0);
        Tok_StreamPush(t, &s, 0x9F);
        EXPECT_EQ(Tok_StreamFlush(&s), "\xEF\xBF\xBD");
        EXPECT_EQ(Tok_StreamFlush(&s), "");
    }

    // ASCII byte emits immediately.
    {
        TokStream s;
        EXPECT_EQ(Tok_StreamPush(t, &s, 97), "a");
    }

    // Token 259 == "hello" (multi-byte token, all ASCII).
    {
        TokStream s;
        EXPECT_EQ(Tok_StreamPush(t, &s, 259), "hello");
    }
}
#endif // RAYLIBGAME_UNIT_TESTS
