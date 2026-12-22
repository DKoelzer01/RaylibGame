#include "llm/llm_traindata.h"

#include <cstdio>

#include "llm/aijson.h"

// ---- helpers ----

static bool TrainData_HistoryEntry(const AiJson& e, std::string* d, std::string* reply) {
    if (e.kind != AiJson::Obj) return false;
    const AiJson* jd = e.Get("d");
    const AiJson* jr = e.Get("reply");
    if (jd == nullptr || jd->kind != AiJson::Str) return false;
    if (jr == nullptr || jr->kind != AiJson::Str) return false;
    *d = jd->s;
    *reply = jr->s;
    return true;
}

static bool TrainData_AppendMsg(const LlmTokenizer& t, const LlmChatMessage& msg, bool trained,
                                std::vector<int32_t>* ids, std::vector<uint8_t>* mask, std::string* err) {
    std::vector<int32_t> seg;
    if (!Tok_ChatML(t, {msg}, false, &seg, err)) return false;
    ids->insert(ids->end(), seg.begin(), seg.end());
    mask->insert(mask->end(), seg.size(), static_cast<uint8_t>(trained ? 1 : 0));
    return true;
}

enum class TrainDataLine { Ok, Malformed, Fatal };

static TrainDataLine TrainData_ParseLine(const std::string& line, const LlmTokenizer& t,
                                         const LlmTrainDataOptions& opt, LlmTrainExample* ex,
                                         std::string* err) {
    AiJson j;
    if (!AiJson_Parse(line, &j, err)) return TrainDataLine::Malformed;
    if (j.kind != AiJson::Obj) return TrainDataLine::Malformed;

    const AiJson* s = j.Get("system");
    const AiJson* h = j.Get("history");
    const AiJson* d = j.Get("d");
    const AiJson* g = j.Get("target");
    if (s == nullptr || s->kind != AiJson::Str) return TrainDataLine::Malformed;
    if (h == nullptr || h->kind != AiJson::Arr) return TrainDataLine::Malformed;
    if (d == nullptr || d->kind != AiJson::Str) return TrainDataLine::Malformed;
    if (g == nullptr || g->kind != AiJson::Str) return TrainDataLine::Malformed;

    std::vector<LlmChatMessage> msgs;
    std::vector<bool> trained;

    msgs.push_back({"system", s->s});
    trained.push_back(false);

    for (const AiJson& e : h->arr) {
        std::string hd, hr;
        if (!TrainData_HistoryEntry(e, &hd, &hr)) return TrainDataLine::Malformed;
        msgs.push_back({"user", hd});
        trained.push_back(false);
        msgs.push_back({"assistant", hr});
        trained.push_back(opt.trainOnHistory);
    }

    msgs.push_back({"user", d->s});
    trained.push_back(false);
    msgs.push_back({"assistant", g->s});
    trained.push_back(true);

    ex->ids.clear();
    ex->mask.clear();
    ex->id.clear();
    ex->split.clear();

    const AiJson* id = j.Get("id");
    if (id != nullptr && id->kind == AiJson::Str) ex->id = id->s;
    const AiJson* split = j.Get("split");
    if (split != nullptr && split->kind == AiJson::Str) ex->split = split->s;

    for (size_t i = 0; i < msgs.size(); ++i) {
        if (!TrainData_AppendMsg(t, msgs[i], trained[i], &ex->ids, &ex->mask, err)) {
            return TrainDataLine::Fatal;
        }
    }

    return TrainDataLine::Ok;
}

// ---- LlmTrainDataLoad ----

bool LlmTrainDataLoad(const std::string& path, const LlmTokenizer& t, const LlmTrainDataOptions& opt,
                      std::vector<LlmTrainExample>* out, size_t* skipped, std::string* err) {
    if (skipped != nullptr) *skipped = 0;

    FILE* f = fopen(path.c_str(), "rb");
    if (f == nullptr) {
        if (err != nullptr) *err = "cannot open " + path;
        return false;
    }

    std::string text;
    char buf[4096];
    size_t got;
    while ((got = fread(buf, 1, sizeof(buf), f)) > 0) text.append(buf, got);
    fclose(f);

    size_t pos = 0;
    while (pos < text.size()) {
        size_t nl = text.find('\n', pos);
        std::string line = nl == std::string::npos ? text.substr(pos) : text.substr(pos, nl - pos);
        pos = nl == std::string::npos ? text.size() : nl + 1;
        if (line.empty()) continue;

        LlmTrainExample ex;
        std::string lineErr;
        TrainDataLine res = TrainData_ParseLine(line, t, opt, &ex, &lineErr);
        if (res == TrainDataLine::Fatal) {
            if (err != nullptr) *err = lineErr;
            return false;
        }
        if (res == TrainDataLine::Malformed) {
            if (skipped != nullptr) ++*skipped;
            continue;
        }
        out->push_back(std::move(ex));
    }

    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"
#include <filesystem>
#include <fstream>

class LlmTrainDataTest : public ::testing::Test {
protected:
    void SetUp() override {
        Tok_FixtureParts(&tokens, &merges, &types);
        std::string err;
        ASSERT_TRUE(Tok_FromParts(tokens, merges, types, "qwen2", -1, 510, 508, &t, &err));
        path = (std::filesystem::path(UnitTest::ScratchDir()) / "traindata.jsonl").string();
    }
    void TearDown() override { std::remove(path.c_str()); }
    void Write(const std::string& text) const {
        std::ofstream f(path, std::ios::binary | std::ios::trunc);
        f << text;
    }
    std::vector<std::string> tokens, merges;
    std::vector<uint8_t> types;
    LlmTokenizer t;
    std::string path;
};

static std::vector<int32_t> Seg(const LlmTokenizer& t, const std::string& role, const std::string& content) {
    std::vector<int32_t> ids;
    std::string err;
    EXPECT_TRUE(Tok_ChatML(t, {{role, content}}, false, &ids, &err)) << err;
    return ids;
}

TEST_F(LlmTrainDataTest, MasksFinalAssistantTurnOnly) {
    const std::string line1 = R"({"id":"e1t1","split":"train","episode":1,"turn":1,"system":"sys","history":[],"d":"round: 0/3\ndeal: none","target":"offer stern\nhi there\n- \n","parsed":{},"meta":{}})";
    const std::string line2 = R"({"id":"e1t2","split":"train","episode":1,"turn":2,"system":"sys","history":[{"d":"round: 1/3\ndeal: none","reply":"offer calm\nhi\n- \n"}],"d":"round: 2/3\ndeal: none","target":"offer stern\nthanks\n- \n","parsed":{"act":"offer"},"meta":{"seed":7}})";
    const std::string line3 = R"({"id":"bad",)";
    Write(line1 + "\n" + line2 + "\n" + line3 + "\n");

    LlmTrainDataOptions opt;
    std::vector<LlmTrainExample> out;
    size_t skipped = 0;
    std::string err;
    ASSERT_TRUE(LlmTrainDataLoad(path, t, opt, &out, &skipped, &err)) << err;
    EXPECT_EQ(skipped, 1u);
    ASSERT_EQ(out.size(), 2u);

    std::vector<int32_t> want;
    auto append = [&want](const std::vector<int32_t>& ids) { want.insert(want.end(), ids.begin(), ids.end()); };
    append(Seg(t, "system", "sys"));
    append(Seg(t, "user", "round: 0/3\ndeal: none"));
    append(Seg(t, "assistant", "offer stern\nhi there\n- \n"));
    ASSERT_EQ(out[0].ids, want);
    ASSERT_EQ(out[0].mask.size(), want.size());
    const size_t start0 = want.size() - Seg(t, "assistant", "offer stern\nhi there\n- \n").size();
    for (size_t i = 0; i < out[0].mask.size(); ++i) {
        EXPECT_EQ(out[0].mask[i], i < start0 ? 0 : 1) << i;
    }
    EXPECT_EQ(out[0].id, "e1t1");
    EXPECT_EQ(out[0].split, "train");

    want.clear();
    append(Seg(t, "system", "sys"));
    append(Seg(t, "user", "round: 1/3\ndeal: none"));
    append(Seg(t, "assistant", "offer calm\nhi\n- \n"));
    append(Seg(t, "user", "round: 2/3\ndeal: none"));
    append(Seg(t, "assistant", "offer stern\nthanks\n- \n"));
    ASSERT_EQ(out[1].ids, want);
    ASSERT_EQ(out[1].mask.size(), want.size());
    const size_t start1 = want.size() - Seg(t, "assistant", "offer stern\nthanks\n- \n").size();
    for (size_t i = 0; i < out[1].mask.size(); ++i) {
        EXPECT_EQ(out[1].mask[i], i < start1 ? 0 : 1) << i;
    }
    EXPECT_EQ(out[1].id, "e1t2");
    EXPECT_EQ(out[1].split, "train");
}

TEST_F(LlmTrainDataTest, TrainOnHistoryMasksReplies) {
    const std::string line1 = R"({"id":"e1t1","split":"train","episode":1,"turn":1,"system":"sys","history":[],"d":"round: 0/3\ndeal: none","target":"offer stern\nhi there\n- \n","parsed":{},"meta":{}})";
    const std::string line2 = R"({"id":"e1t2","split":"train","episode":1,"turn":2,"system":"sys","history":[{"d":"round: 1/3\ndeal: none","reply":"offer calm\nhi\n- \n"}],"d":"round: 2/3\ndeal: none","target":"offer stern\nthanks\n- \n","parsed":{"act":"offer"},"meta":{"seed":7}})";
    const std::string line3 = R"({"id":"bad",)";
    Write(line1 + "\n" + line2 + "\n" + line3 + "\n");

    LlmTrainDataOptions opt;
    opt.trainOnHistory = true;
    std::vector<LlmTrainExample> out;
    size_t skipped = 0;
    std::string err;
    ASSERT_TRUE(LlmTrainDataLoad(path, t, opt, &out, &skipped, &err)) << err;
    EXPECT_EQ(skipped, 1u);
    ASSERT_EQ(out.size(), 2u);

    std::vector<int32_t> want;
    auto append = [&want](const std::vector<int32_t>& ids) { want.insert(want.end(), ids.begin(), ids.end()); };
    append(Seg(t, "system", "sys"));
    append(Seg(t, "user", "round: 0/3\ndeal: none"));
    append(Seg(t, "assistant", "offer stern\nhi there\n- \n"));
    ASSERT_EQ(out[0].ids, want);
    ASSERT_EQ(out[0].mask.size(), want.size());
    const size_t start0 = want.size() - Seg(t, "assistant", "offer stern\nhi there\n- \n").size();
    for (size_t i = 0; i < out[0].mask.size(); ++i) {
        EXPECT_EQ(out[0].mask[i], i < start0 ? 0 : 1) << i;
    }

    want.clear();
    const size_t sysStart = 0;
    const size_t userStart = sysStart + Seg(t, "system", "sys").size();
    const size_t replyStart = userStart + Seg(t, "user", "round: 1/3\ndeal: none").size();
    const size_t dStart = replyStart + Seg(t, "assistant", "offer calm\nhi\n- \n").size();
    const size_t targetStart = dStart + Seg(t, "user", "round: 2/3\ndeal: none").size();
    append(Seg(t, "system", "sys"));
    append(Seg(t, "user", "round: 1/3\ndeal: none"));
    append(Seg(t, "assistant", "offer calm\nhi\n- \n"));
    append(Seg(t, "user", "round: 2/3\ndeal: none"));
    append(Seg(t, "assistant", "offer stern\nthanks\n- \n"));
    ASSERT_EQ(out[1].ids, want);
    ASSERT_EQ(out[1].mask.size(), want.size());
    for (size_t i = 0; i < out[1].mask.size(); ++i) {
        const bool trained = (i >= replyStart && i < dStart) || i >= targetStart;
        EXPECT_EQ(out[1].mask[i], trained ? 1 : 0) << i;
    }
    EXPECT_EQ(out[1].id, "e1t2");
    EXPECT_EQ(out[1].split, "train");
}
#endif  // RAYLIBGAME_UNIT_TESTS
