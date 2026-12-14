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
