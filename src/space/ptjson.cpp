#include "ptjson.h"

#include <cstddef>
#include <string>
#include <vector>

namespace {

void AppendHex(std::string& out, unsigned char value) {
    static const char digits[] = "0123456789abcdef";
    out += "\\u00";
    out += digits[(value >> 4) & 0x0F];
    out += digits[value & 0x0F];
}

void AppendUtf8(std::string& out, unsigned int cp) {
    if (cp < 0x80) {
        out += static_cast<char>(cp);
    } else if (cp < 0x800) {
        out += static_cast<char>(0xC0 | (cp >> 6));
        out += static_cast<char>(0x80 | (cp & 0x3F));
    } else if (cp < 0x10000) {
        out += static_cast<char>(0xE0 | (cp >> 12));
        out += static_cast<char>(0x80 | ((cp >> 6) & 0x3F));
        out += static_cast<char>(0x80 | (cp & 0x3F));
    } else {
        out += static_cast<char>(0xF0 | (cp >> 18));
        out += static_cast<char>(0x80 | ((cp >> 12) & 0x3F));
        out += static_cast<char>(0x80 | ((cp >> 6) & 0x3F));
        out += static_cast<char>(0x80 | (cp & 0x3F));
    }
}

bool HexValue(char c, unsigned int& value) {
    if (c >= '0' && c <= '9') value = static_cast<unsigned int>(c - '0');
    else if (c >= 'a' && c <= 'f') value = static_cast<unsigned int>(c - 'a' + 10);
    else if (c >= 'A' && c <= 'F') value = static_cast<unsigned int>(c - 'A' + 10);
    else return false;
    return true;
}

bool ReadHex4(const std::string& s, size_t& i, unsigned int& cp) {
    if (i + 4 > s.size()) return false;
    cp = 0;
    for (int k = 0; k < 4; ++k) {
        unsigned int digit = 0;
        if (!HexValue(s[i++], digit)) return false;
        cp = cp * 16 + digit;
    }
    return true;
}

} // namespace

std::string PtJson_Escape(const std::string& s) {
    std::string out;
    for (unsigned char c : s) {
        switch (c) {
        case '"': out += "\\\""; break;
        case '\\': out += "\\\\"; break;
        case '\n': out += "\\n"; break;
        case '\r': out += "\\r"; break;
        case '\t': out += "\\t"; break;
        default:
            if (c < 0x20) AppendHex(out, c);
            else out += static_cast<char>(c);
            break;
        }
    }
    return out;
}

std::string PtJson_ChatRequest(const std::string& model, const std::string& system, const std::string& user, int maxTokens, const std::string& imageB64) {
    std::string result = "{\"model\":\"" + PtJson_Escape(model) + "\",\"messages\":[{\"role\":\"system\",\"content\":\"" +
        PtJson_Escape(system) + "\"}";
    if (imageB64.empty()) {
        result += ",{\"role\":\"user\",\"content\":\"" + PtJson_Escape(user) + "\"}";
    } else {
        // Base64 needs no escaping: its alphabet never contains JSON special characters.
        result += ",{\"role\":\"user\",\"content\":[{\"type\":\"text\",\"text\":\"" + PtJson_Escape(user) +
            "\"},{\"type\":\"image_url\",\"image_url\":{\"url\":\"data:image/png;base64," + imageB64 + "\"}}]}";
    }
    result += "],\"max_tokens\":" + std::to_string(maxTokens) + ",\"stream\":false}";
    return result;
}

bool PtJson_Content(const std::string& body, std::string& out) {
    out.clear();
    const std::string key = "\"content\"";
    size_t pos = 0;
    while ((pos = body.find(key, pos)) != std::string::npos) {
        size_t i = pos + key.size();
        while (i < body.size() && body[i] == ' ') ++i;
        if (i >= body.size() || body[i] != ':') {
            ++pos;
            continue;
        }
        ++i;
        while (i < body.size() && body[i] == ' ') ++i;
        if (i >= body.size() || body[i] != '"') {
            ++pos;
            continue;
        }
        ++i;
        std::string value;
        while (i < body.size()) {
            const char c = body[i++];
            if (c == '"') {
                out = value;
                return true;
            }
            if (c != '\\') {
                value += c;
                continue;
            }
            if (i >= body.size()) break;
            const char e = body[i++];
            switch (e) {
            case '"': value += '"'; break;
            case '\\': value += '\\'; break;
            case '/': value += '/'; break;
            case 'n': value += '\n'; break;
            case 'r': value += '\r'; break;
            case 't': value += '\t'; break;
            case 'b': value += '\b'; break;
            case 'f': value += '\f'; break;
            case 'u': {
                unsigned int cp = 0;
                if (!ReadHex4(body, i, cp)) return false;
                AppendUtf8(value, cp);
                break;
            }
            default:
                value += e;
                break;
            }
        }
        return false;
    }
    return false;
}

bool PtJson_Usage(const std::string& body, int& promptTokens, int& completionTokens) {
    bool foundPrompt = false, foundCompletion = false;
    promptTokens = 0;
    completionTokens = 0;

    // Scan for "prompt_tokens"
    const std::string keyP = "\"prompt_tokens\"";
    size_t pos = body.find(keyP);
    if (pos != std::string::npos) {
        size_t i = pos + keyP.size();
        while (i < body.size() && body[i] == ' ') ++i;
        if (i < body.size() && body[i] == ':') {
            ++i;
            while (i < body.size() && body[i] == ' ') ++i;
            int val = 0;
            while (i < body.size() && body[i] >= '0' && body[i] <= '9') {
                val = val * 10 + (body[i] - '0');
                ++i;
            }
            promptTokens = val;
            foundPrompt = true;
        }
    }

    // Scan for "completion_tokens"
    const std::string keyC = "\"completion_tokens\"";
    pos = body.find(keyC);
    if (pos != std::string::npos) {
        size_t i = pos + keyC.size();
        while (i < body.size() && body[i] == ' ') ++i;
        if (i < body.size() && body[i] == ':') {
            ++i;
            while (i < body.size() && body[i] == ' ') ++i;
            int val = 0;
            while (i < body.size() && body[i] >= '0' && body[i] <= '9') {
                val = val * 10 + (body[i] - '0');
                ++i;
            }
            completionTokens = val;
            foundCompletion = true;
        }
    }

    if (foundPrompt && foundCompletion) return true;
    promptTokens = 0;
    completionTokens = 0;
    return false;
}

std::string PtPrompt_Build(const std::string& handbook, const std::vector<std::string>& turns, const std::string& obsText) {
    std::string prompt;
    prompt += "HANDBOOK (your own notes):\n";
    prompt += handbook.empty() ? "(empty)" : handbook;
    prompt += "\n\nRECENT TURNS:\n";
    if (turns.empty()) {
        prompt += "(none)";
    } else {
        const size_t start = turns.size() > 8 ? turns.size() - 8 : 0;
        for (size_t i = start; i < turns.size(); ++i) {
            if (i != start) prompt += "\n";
            prompt += turns[i];
        }
    }
    prompt += "\n\nNOW:\n";
    prompt += obsText;
    return prompt;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(PtJson, RoundTrip) {
    const std::string text = "say \"hi\"\nback\\slash\ttab \xc3\xa9";
    const std::string request = PtJson_ChatRequest("model", "system", text, 100);
    const std::string body = "{\"choices\":[{\"message\":{\"role\":\"assistant\",\"content\":\"" +
        PtJson_Escape(text) + "\"}}]}";
    std::string out;
    EXPECT_TRUE(PtJson_Content(body, out));
    EXPECT_EQ(out, text);
    EXPECT_NE(request.find(PtJson_Escape(text)), std::string::npos);
}

TEST(PtJson, Request) {
    EXPECT_EQ(PtJson_ChatRequest("m", "s", "u", 400),
        "{\"model\":\"m\",\"messages\":[{\"role\":\"system\",\"content\":\"s\"},{\"role\":\"user\",\"content\":\"u\"}],\"max_tokens\":400,\"stream\":false}");
}

TEST(PtJson, RequestWithImage) {
    EXPECT_EQ(PtJson_ChatRequest("m", "s", "u", 400, "QUJD"),
        "{\"model\":\"m\",\"messages\":[{\"role\":\"system\",\"content\":\"s\"},{\"role\":\"user\",\"content\":[{\"type\":\"text\",\"text\":\"u\"},{\"type\":\"image_url\",\"image_url\":{\"url\":\"data:image/png;base64,QUJD\"}}]}],\"max_tokens\":400,\"stream\":false}");
}

TEST(PtJson, Escape) {
    EXPECT_EQ(PtJson_Escape(std::string(1, static_cast<char>(0x01))), "\\u0001");
}

TEST(PtJson, Unicode) {
    std::string out;
    EXPECT_TRUE(PtJson_Content("{\"content\":\"AA\\u00e9\"}", out));
    EXPECT_EQ(out, "AA\xc3\xa9");
}

TEST(PtJson, Fixture) {
    const std::string body = "{\"id\":\"x\",\"choices\":[{\"index\":0,\"message\":{\"role\":\"assistant\",\"content\":\"THINK: need logs\\nACT: gather tree 2\"},\"finish_reason\":\"stop\"}],\"usage\":{\"prompt_tokens\":10,\"completion_tokens\":5}}";
    std::string out;
    EXPECT_TRUE(PtJson_Content(body, out));
    EXPECT_EQ(out, "THINK: need logs\nACT: gather tree 2");
}

TEST(PtJson, Missing) {
    std::string out = "stale";
    EXPECT_FALSE(PtJson_Content("{\"choices\":[]}", out));
    EXPECT_TRUE(out.empty());
}

TEST(PtPrompt, Order) {
    std::vector<std::string> turns;
    for (int i = 0; i < 10; ++i) turns.push_back("turn " + std::to_string(i));
    const std::string prompt = PtPrompt_Build("hand", turns, "obs");
    const size_t handbook = prompt.find("HANDBOOK");
    const size_t recent = prompt.find("RECENT TURNS");
    const size_t now = prompt.find("NOW");
    EXPECT_NE(handbook, std::string::npos);
    EXPECT_NE(recent, std::string::npos);
    EXPECT_NE(now, std::string::npos);
    EXPECT_LT(handbook, recent);
    EXPECT_LT(recent, now);
    EXPECT_EQ(prompt.find("turn 0"), std::string::npos);
    EXPECT_EQ(prompt.find("turn 1"), std::string::npos);
    EXPECT_NE(prompt.find("turn 2"), std::string::npos);
    EXPECT_NE(prompt.find("turn 9"), std::string::npos);
    EXPECT_NE(PtPrompt_Build("", turns, "obs").find("(empty)"), std::string::npos);
}

TEST(PtJson, UsagePresent) {
    int p = 0, c = 0;
    ASSERT_TRUE(PtJson_Usage("{\"usage\":{\"prompt_tokens\":123,\"completion_tokens\":45}}", p, c));
    EXPECT_EQ(p, 123);
    EXPECT_EQ(c, 45);
}
TEST(PtJson, UsageAbsent) {
    int p = 7, c = 9;
    EXPECT_FALSE(PtJson_Usage("{\"choices\":[]}", p, c));
    EXPECT_EQ(p, 0);
    EXPECT_EQ(c, 0);
}
#endif
