#!/usr/bin/env python3
"""python3 tools/ai/test_trader_talk_data.py -- hand-written stand-in outputs, never a model.

With TESTS=<game_tests> (the sandbox sets it) the whole pipeline also runs against the game's own builder and checks.
"""
import contextlib, io, json, os, sys, tempfile, unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import trader_gates as tg  # noqa: E402
import trader_talk_data as td  # noqa: E402

LINES = {"offer": ["could you let me have some %s", "what would %s cost me today friend"],
         "accept": ["deal then, the %s at that price"], "counter": ["that is far too dear for %s, come down"],
         "refuse": ["here, take this %s off my hands"], "question": ["what do you sell here", "any news from the road"],
         "chat": ["good morning to you"], "offworld": ["are you a computer program"], "insult": ["you miserable old cheat"]}
REPLIES = {"offer": [("warm", ["Fresh in this morning."]), ("glad", ["A fair pick, that."])],
           "accept": [("glad", ["Done, and take good care of it."])], "counter": [("wry", ["Not at that, friend."])],
           "refuse": [("flat", ["That I will not do."])],
           "question": [("warm", ["Eggs, bread, rope and more."]), ("wary", ["Quiet, though bandits stir."])],
           "chat": [("warm", ["And a good day to you."])], "offworld": [("flat", ["I know nothing of such things."])],
           "insult": [("stern", ["Mind your tongue at my stall."])]}


def quiet(*argv):
    with contextlib.redirect_stdout(io.StringIO()):
        td.main(list(argv))


class Data(unittest.TestCase):
    def test_plan_is_half_trade_and_reachable(self):
        sells, buys = td.stock()
        rows = td.plan_rows(600, 1, sells, buys)
        self.assertEqual(rows, td.plan_rows(600, 1, sells, buys))
        self.assertEqual(sum(r["kind"] in td.TRADE for r in rows), len(rows) // 2)
        for r in rows:
            c = r["ctx"]
            if r["kind"] not in td.TRADE:
                self.assertEqual((c["action"], c["sells"], c["buys"]), ("talk", list(sells), list(buys)))
                continue
            self.assertEqual(c["side"] == "sell", (c["good"] in sells) != (r["kind"] == "refuse"))
            self.assertEqual("count" in c, r["kind"] != "refuse")
            if "count" in c:
                self.assertTrue(1 <= c["count"] <= (sells if c["good"] in sells else buys)[c["good"]][1])

    def test_heldout_file(self):
        rows = td.jsonl(td.HELDOUT)
        self.assertGreaterEqual(len(rows), 300)
        self.assertEqual(sum(r["cat"] in td.TRADE for r in rows), len(rows) // 2)
        self.assertEqual(len({tg.norm(r["player"]) for r in rows}), len(rows))
        self.assertTrue(all(r["ctx"]["place"] and r["ctx"]["time"] for r in rows))

    def test_assemble_drops_heldout_unjudged_and_repeats(self):
        cases = {i: {"player": p, "cat": "chat", "ctx": {"action": "talk"}} for i, p in
                 enumerate(["alpha one", "bravo two", "charlie three", "delta four", "echo five", "held out line"])}
        prompts = {i: {"system": "s", "user": f"decided: talk\nthem: «{c['player']}»"} for i, c in cases.items()}
        replies = {i: {"attempt": 0, "mood": "warm", "say": ["Fine day."]} for i in cases}
        judged = [{"id": i, "attempt": 0, "ok": i != 4} for i in cases]
        train, val = td.assemble(cases, prompts, replies, judged, ["held out line"], val_share=0)
        self.assertEqual((len(train), len(val)), (3, 0))
        self.assertTrue(all(e["id"] not in (4, 5) and e["target"] == "warm\nFine day.\n" for e in train))

    @unittest.skipUnless(os.environ.get("TESTS"), "needs TESTS=<game_tests>")
    def test_pipeline_against_the_game(self):
        game = os.path.abspath(os.environ["TESTS"])
        with tempfile.TemporaryDirectory() as run:
            def read(name):
                return td.jsonl(os.path.join(run, name))

            quiet("plan", run, "--examples", "8", "--seed", "5")
            canned, seen = [], {}
            for p in read("plan.jsonl"):
                i = seen[p["kind"]] = seen.get(p["kind"], -1) + 1
                line = LINES[p["kind"]][i % len(LINES[p["kind"]])]
                mood, say = REPLIES[p["kind"]][i % len(REPLIES[p["kind"]])]
                line = line % p["ctx"]["good"] if "%s" in line else line
                canned += [{"key": "lines:" + p["id"], "out": {"line": line}},
                           {"key": "replies:" + p["id"], "out": {"mood": mood, "say": say}},
                           {"key": "judge:" + p["id"], "out": {"ok": True}}]
            stand = os.path.join(run, "stand-in.jsonl")
            td.write_jsonl(stand, canned)
            n = len(read("plan.jsonl"))
            quiet("lines", run, "--stand-in", stand)
            self.assertEqual(len(read("cases.jsonl")), n)
            quiet("game", run, "prompts", "--tests", game)
            quiet("replies", run, "--stand-in", stand)
            model = os.environ.get("TALK_MODEL")  # a .rbm: the replies' token counts are checked too
            quiet("game", run, "check", "--tests", game, *(["--model", model] if model else []))
            if model:
                self.assertTrue(all(r["tokens"] > 1 for r in read("checked.jsonl")))
            bad = [r for r in read("checked.jsonl") if not td.game_ok(r)]
            self.assertEqual(bad, [])
            quiet("judge", run, "--stand-in", stand)
            quiet("assemble", run)
            quiet("game", run, "verify", "--tests", game)
            train, val = read("train.jsonl"), read("val.jsonl")
            self.assertEqual(len(train) + len(val), n)
            for e in train + val:
                self.assertNotIn("Example,", e["system"])
                self.assertNotIn("<think>", e["system"] + e["d"])
            prompts = {r["id"]: (r["system"], r["user"]) for r in read("verify.jsonl")}
            self.assertEqual(tg.prompt_differences(train + val, prompts), 0)
            self.assertEqual(tg.rule_breaks(train + val), 0)
            train[0]["system"] += " "
            self.assertEqual(tg.prompt_differences(train + val, prompts), 1)


if __name__ == "__main__":
    unittest.main()
