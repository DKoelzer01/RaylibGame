// trader/kv-game: eval/kv-game only (#3123, never merged). Two trader conversations of two turns through
// Trader_TalkBegin/Pump inside the game with a world loaded, on the real weights under models/. Run it with
// RAYLIBGAME_LLM_CONV_KV=1 and =0 and compare the KVGAME lines.
#include "scenario.h"
#include "trader.h"
#include "llm.h"
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <string>
#include <thread>

void Llm_KvGameStats(int* loaded, size_t* convs, size_t* slabBytes, size_t* prefixBytes);

static long KvGameStatusKiB(const char* key) {
    std::ifstream f("/proc/self/status");
    std::string line;
    while (std::getline(f, line))
        if (line.compare(0, std::strlen(key), key) == 0) return std::atol(line.c_str() + std::strlen(key));
    return -1;
}

static const char* KvGameMode() {
    const char* v = getenv("RAYLIBGAME_LLM_CONV_KV");
    return v && std::strcmp(v, "1") == 0 ? "on" : "off";
}

static void KvGameReading(const char* when) {
    int loaded = 0;
    size_t convs = 0, slab = 0, prefix = 0;
    Llm_KvGameStats(&loaded, &convs, &slab, &prefix);
    printf("KVGAME MEM mode=%s at=%s loaded=%d convs=%zu slab_bytes=%zu prefix_bytes=%zu rss_kib=%ld hwm_kib=%ld\n",
           KvGameMode(), when, loaded, convs, slab, prefix, KvGameStatusKiB("VmRSS:"), KvGameStatusKiB("VmHWM:"));
    fflush(stdout);
}

SCENARIO("trader/kv-game") {
    s.tags = { "local" };
    s.realTime = true;
    s.timeout = 3000.0;

    s.step("two conversations of two turns", 3000.0, [](ScenarioCtx& c) {
        static const char* const lines[2][2] = { { "Hello, what do you sell?", "Good day. How much is one egg?" },
                                                 { "I will take two of them.", "That is too dear, can you go lower?" } };
        static TraderRecord rec[2];
        static int64_t copper[2] = { 5000, 5000 };
        static std::map<std::string, int64_t> items[2];
        static Trader_Conversation conv[2];
        static TraderTalk talk;
        static int n = 0;       // exchanges finished
        static bool busy = false, ready = false;
        static std::chrono::steady_clock::time_point t0;
        c.waitingForWall("engine reply");
        if (!ready) {
            for (int i = 0; i < 2; ++i) {
                std::string err;
                if (!Trader_LoadStock("resources/data/trader_stock.txt", &rec[i], &err)) { c.fail(err); return true; }
                items[i] = { { "egg", 2 } };
                conv[i].time = "morning";   // fixed, so both runs send the same text whatever the sim clock says
                conv[i].place = "open plains";
            }
            Trader_TalkSetDeadlineForTests(3000.0);   // -O1: far past the 4 s of the game
            KvGameReading("world_ready");
            ready = true;
        }
        const int turn = n / 2, k = n % 2;
        if (!busy) {
            t0 = std::chrono::steady_clock::now();
            Trader_TalkBegin(talk, rec[k], lines[turn][k], &conv[k], &copper[k], &items[k], &c.world);
            busy = true;
        }
        Trader_TalkPump(talk);
        if (Trader_TalkBusy(talk)) {
            std::this_thread::sleep_for(std::chrono::milliseconds(100));   // leave the CPU to the engine thread
            return false;
        }
        const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        printf("KVGAME TALK mode=%s turn=%d conv=%d state=%s fallback=%d reason=[%s] sec=%.1f history=%zu\n", KvGameMode(), turn, k,
               talk.state == TraderTalkState::Done ? "done" : "failed", talk.reply.usedFallback ? 1 : 0,
               talk.reply.reason.c_str(), sec, conv[k].history.size());
        char when[32];
        std::snprintf(when, sizeof when, "turn%d_conv%d", turn, k);
        KvGameReading(when);
        Trader_TalkCancel(talk);
        busy = false;
        if (++n < 4) return false;
        int loaded = 0;
        size_t convs = 0, slab = 0, prefix = 0;
        Llm_KvGameStats(&loaded, &convs, &slab, &prefix);
        printf("KVGAME RESULT mode=%s rss_kib=%ld hwm_kib=%ld convs=%zu slab_bytes=%zu prefix_bytes=%zu\n", KvGameMode(),
               KvGameStatusKiB("VmRSS:"), KvGameStatusKiB("VmHWM:"), convs, slab, prefix);
        fflush(stdout);
        c.check("four exchanges", true);
        Trader_TalkSetDeadlineForTests(4.0);
        return true;
    });
}
