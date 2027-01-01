#!/usr/bin/env python3
"""python3 tools/ai/test_trader_gates.py -- placeholder tokens only, no dataset text."""
import json, os, sys, tempfile, unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import trader_gates as tg  # noqa: E402


def ex(say, line, intent="offer"):
    return {"d": f"them: «{line}»", "history": [], "parsed": {"say": [say], "act": "a", "mood": "m"},
            "meta": {"intent": intent, "adversarial": None}}


def rows(train, val, gate=("qqqq",)):
    return {r[0]: r[3] for r in tg.training_gates(train, val, list(gate))[0]}


class Gates(unittest.TestCase):
    def test_cross_split_exact_and_near(self):
        base = "alpha bravo charlie delta echo foxtrot golf hotel"
        r = rows([ex(base, "one two")], [ex(base + "x", "one two")])
        self.assertFalse(r["a) val/train reply speech (turn or history): near"])
        self.assertTrue(r["a) val/train reply speech (turn or history): exact"])
        self.assertFalse(r["a) val/train player line (turn or history): exact"])

    def test_cross_split_history(self):
        said, line = "alpha bravo charlie delta echo foxtrot golf", "india juliett kilo lima mike november oscar"

        def with_history(e, d, reply):
            e["history"] = [{"d": f"them: «{d}»", "reply": f"chat calm\n{reply}\n-\n"}]
            return e

        def check(train, val, name, exact, near):
            r = rows([train], [val])
            self.assertEqual((r[f"a) val/train {name} (turn or history): exact"],
                              r[f"a) val/train {name} (turn or history): near"]), (exact, near), name)

        other = ex("quebec", "romeo")
        for suffix, exact, near in (("", False, True), ("x", True, False)):
            old = with_history(ex("sierra", "tango"), line + suffix, said + suffix)
            for train, val in ((ex(said, line), old), (old, ex(said, line)),
                               (with_history(dict(other), line, said), old)):
                check(train, val, "player line", exact, near)
                check(train, val, "reply speech", exact, near)

    def test_gate_set_history_is_read(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "g.jsonl")
            with open(p, "w") as f:
                f.write(json.dumps({"player": "uniform", "history": [
                    {"turn": "them: «victor whiskey»", "reply": "chat calm\nxray|yankee\n-\n"}]}) + "\n")
            players, said = tg.gate_set(p)
        self.assertEqual((players, said), (["uniform", "victor whiskey"], ["xray yankee"]))
        r = {x[0]: x[3] for x in tg.training_gates([ex("xray yankee", "one")], [ex("bravo", "two")], players, said)[0]}
        self.assertFalse(r["a) train/gate sets reply speech (turn or history): exact"])

    def test_each_gate_file_must_have_lines(self):
        with tempfile.TemporaryDirectory() as d:
            for split in ("train", "val"):
                with open(os.path.join(d, split + ".jsonl"), "w") as f:
                    f.write(json.dumps(ex(split, split)) + "\n")
            good = os.path.join(d, "good.jsonl")
            with open(good, "w") as f:
                f.write(json.dumps({"player": "uniform"}) + "\n")
            for i, text in enumerate(("", '{"text": "uniform"}\n', '{"player": ""}\n')):
                bad = os.path.join(d, f"bad{i}.jsonl")
                with open(bad, "w") as f:
                    f.write(text)
                prompts = os.path.join(d, "p.jsonl")
                with open(prompts, "w") as f:
                    f.write('{"id": "x", "system": "s", "user": "u"}\n')
                with self.assertRaises(SystemExit) as c:
                    tg.main([d, "--prompts", prompts, "--gate-set", good, "--gate-set", bad])
                self.assertIn(bad, str(c.exception.code))

    def test_gate_set_hit_in_history(self):
        e = ex("alpha", "one")
        e["history"] = [{"d": "them: «zulu yankee»", "reply": "chat calm\nxray\n-\n"}]
        r = rows([e], [ex("bravo", "two")], ["zulu yankee"])
        self.assertFalse(r["a) train/gate sets player line (turn or history): exact"])

    def test_non_latin_lines_are_compared(self):
        self.assertTrue(tg.norm("ЖЖЖ 1") == "жжж" and tg.norm("!!") == "!!")

    def test_coverage_under_half(self):
        r = rows([ex("alpha", "one")], [ex("bravo", "two")])
        self.assertTrue(r["c) kept offer"])
        self.assertFalse(r["c) kept accept"])

    def test_near_index_matches_brute_force(self):
        lines = ["abcdefghij" * 2, "abcdefghij" * 2 + "k", "mnopqrstuv", "mnopqrstuw", "zzzz"]
        for i, s in enumerate(lines):
            idx = tg.Index(lines)
            for t in lines[:i]:
                idx.add(t)
            brute = any(len(tg.grams(s) & tg.grams(t)) / len(tg.grams(s) | tg.grams(t)) >= tg.NEAR for t in lines[:i])
            self.assertEqual(idx.near(s), brute)

    def test_any_byte_difference_from_the_game_fails(self):
        e = {"id": "a", "system": "S", "d": "them: «hi»", "history": []}
        same = {"a": ("S", "them: «hi»")}
        self.assertEqual(tg.prompt_differences([e], same), 0)
        for bad in ({"a": ("S ", "them: «hi»")}, {"a": ("S", "them:  «hi»")}, {"b": ("S", "them: «hi»")}, {}):
            self.assertEqual(tg.prompt_differences([e], bad), 1, bad)
        self.assertEqual(tg.prompt_differences([dict(e, history=[{}])], same), 1)

    def test_reply_rules(self):
        turn = "tier: neutral\ntone: plain\ndecided: offer/sell/egg/2\nthem: «could I get two of your eggs today»"
        self.assertEqual(tg.reply_faults(turn, "warm", ["Two eggs, fresh this morning.", "Yours if you like."]), [])
        for mood, say in (("happy", ["Fine."]), ("warm", []), ("warm", ["One.", "Two.", "Three."]),
                          ("warm", ["No end punctuation"]), ("warm", ["x" * 60 + "."]), ("warm", ["Nine copper."]),
                          ("warm", ["Cheap, each one."]), ("warm", ["Five of them."]), ("warm", ["Eggs for 4 of us."]),
                          ("warm", ["Could I get two, you say?"])):
            self.assertNotEqual(tg.reply_faults(turn, mood, say), [], (mood, say))
        hello = "tier: neutral\ntone: plain\ndecided: talk\nthem: «good morning»"
        self.assertEqual(tg.reply_faults(hello, "warm", ["Good morning.", "Fine day."]), ["copies the player line"])
        many = turn.replace("egg/2", "salt/30")
        self.assertEqual(tg.reply_faults(many, "warm", ["Thirty it is."]), [])
        self.assertNotEqual(tg.reply_faults(turn.replace("egg/2", "salt/21"), "warm", ["Thirty it is."]), [])
        good = {"d": turn, "parsed": {"mood": "warm", "say": ["Fresh today."]}, "target": "warm\nFresh today.\n"}
        self.assertEqual(tg.rule_breaks([good]), 0)
        self.assertEqual(tg.rule_breaks([dict(good, target="warm\nFresh today.")]), 1)

    def test_no_close_on_offer_or_talk(self):
        offer = "tier: neutral\ntone: plain\ndecided: offer/sell/feather/12\nthem: «do you have feathers for sale»"
        talk = "tier: neutral\ntone: plain\ndecided: talk\nthem: «good morning, friend»"
        accept = "tier: neutral\ntone: plain\ndecided: accept/sell/rope/2\nthem: «deal then, two ropes»"
        for turn, say in ((offer, ["Yes, I have a dozen feathers for you.", "Take them and be glad."]),
                          (offer, ["Done, friend."]), (offer, ["The feathers are yours."]),
                          (talk, ["Done, friend, the loaves are yours."]),
                          (talk, ["Take them and be on your way."])):
            self.assertIn("closes the deal", tg.reply_faults(turn, "warm", say), (turn, say))
        self.assertEqual(tg.reply_faults(accept, "glad", ["Done, friend, the ropes are yours."]), [])
        self.assertEqual(tg.reply_faults(offer, "warm", ["I would sell twelve feathers, if you wish."]), [])
        self.assertEqual(tg.reply_faults(talk, "warm", ["Fine day, friend.", "Mind the road."]), [])

    def test_close_on_counter_and_refuse(self):
        counter = "tier: neutral\ntone: plain\ndecided: counter/sell/rope/2\nthem: «too dear, friend»"
        refuse = "tier: neutral\ntone: plain\ndecided: refuse/buy/salt\nthem: «here, take this salt»"
        for turn, say in ((counter, ["Done, friend, the ropes are yours."]),
                          (counter, ["The salt is yours."]),
                          (counter, ["The fine ropes are yours."]),
                          (counter, ["Take it, friend."]),
                          (counter, ["Deal done."]),
                          (refuse, ["The salt is yours."])):
            self.assertIn("closes the deal", tg.reply_faults(turn, "warm", say), (turn, say))
        self.assertEqual(tg.reply_faults(counter, "warm", ["Well done."]), [])
        self.assertEqual(tg.reply_faults(counter, "warm", ["I have done this trade for years."]), [])

    def test_swapped_direction(self):
        sell = "tier: neutral\ntone: plain\ndecided: accept/sell/torch/4\nthem: «deal then, four torches»"
        buy = "tier: neutral\ntone: plain\ndecided: accept/buy/feather/12\nthem: «deal then, a dozen feathers»"
        hides = "tier: neutral\ntone: plain\ndecided: accept/buy/hide/2\nthem: «deal then, two hides»"
        for turn, say in ((sell, ["Glad to take those torches."]),
                          (sell, ["I'll buy them."]),
                          (buy, ["Yes, I have a dozen feathers for you."]),
                          (hides, ["Here are your hides."])):
            self.assertIn("swapped direction", tg.reply_faults(turn, "glad", say), (turn, say))
        self.assertEqual(tg.reply_faults(sell, "glad", ["Done, friend, the torches are yours."]), [])

    def test_pinned_missed_swapped_and_closing(self):
        def turn(a, s, g, n):
            return f"tier: neutral\ntone: plain\ndecided: {a}/{s}/{g}/{n}\nthem: «deal then, {n} of these»"
        T = {"bf": turn("accept", "buy", "feather", 12), "st": turn("accept", "sell", "torch", 4),
             "sr": turn("accept", "sell", "rope", 2), "bb": turn("accept", "buy", "bread", 2),
             "bw": turn("accept", "buy", "wool", 1), "bh": turn("accept", "buy", "hide", 2),
             "cr": turn("counter", "sell", "rope", 2), "os": turn("offer", "sell", "feather", 12),
             "ob": turn("offer", "buy", "feather", 12)}
        talk = "tier: neutral\ntone: plain\ndecided: talk\nthem: «good morning, friend»"
        for k, say in (("bf", ["Yes. Take them and be glad."]), ("bf", ["Done, friend, the feathers are yours."]),
                       ("bh", ["Here are your two hides."]), ("bb", ["Here are your loaves."]),
                       ("st", ["Glad to take your torches."]), ("st", ["I will take the torches."]),
                       ("st", ["I'll take them."])):
            self.assertIn("swapped direction", tg.reply_faults(T[k], "glad", say), (k, say))
        for t, say in ((T["cr"], ["They are yours."]), (T["cr"], ["It's yours, friend."]),
                       (T["cr"], ["Deal done, friend."]), (talk, ["Aye.", "Done, friend."])):
            self.assertIn("closes the deal", tg.reply_faults(t, "warm", say), (t, say))
        for k, say in (("os", ["Will you buy them?"]), ("ob", ["Will you sell them to me?"]),
                       ("ob", ["Will you give them to me?"]), ("sr", ["Done, friend, the ropes are yours."]),
                       ("sr", ["Well done."]), ("sr", ["I have done this trade for years."]),
                       ("bw", ["Done, friend, I'll take that wool."])):
            self.assertEqual(tg.reply_faults(T[k], "glad", say), [], (k, say))

    def test_taker_direction_and_counter_conditional(self):
        def turn(a, s, g, n):
            return f"tier: neutral\ntone: plain\ndecided: {a}/{s}/{g}/{n}\nthem: «deal then»"
        for t, say in ((turn("accept", "sell", "salt", 1), ["Deal, friend, the salt is yours.", "Take it and go with care."]),
                       (turn("accept", "sell", "rope", 6), ["Yes, yours to take.", "Six rope, tied and ready."]),
                       (turn("accept", "sell", "shears", 1), ["Take the shears and go well."]),
                       (turn("accept", "sell", "salt", 1), ["Glad to have you buy.", "Take the salt, friend."]),
                       (turn("accept", "sell", "rope", 2), ["Take them and go on your way."]),
                       (turn("accept", "buy", "feather", 12), ["Yes, yours to sell, friend."]),
                       (turn("accept", "buy", "feather", 12), ["Yes, glad to take them.", "Fair trade, friend."]),
                       (turn("counter", "sell", "rope", 2), ["That is short of what I ask.", "Meet me a little nearer and it is yours."])):
            self.assertEqual(tg.reply_faults(t, "glad" if "/accept/" in t else "warm", say), [], (t, say))
        for t, say in ((turn("accept", "sell", "torch", 4), ["I'll take those torches."]),
                       (turn("accept", "sell", "torch", 4), ["Glad to take those torches.", "Bring them over."])):
            self.assertIn("swapped direction", tg.reply_faults(t, "glad", say), (t, say))
        self.assertIn("closes the deal",
                      tg.reply_faults(turn("offer", "sell", "egg", 2), "warm", ["Sure, friend.", "Those eggs are yours."]))

    def test_counter_conditional_and_buy_yours_to_sell(self):
        def turn(a, s, g, n):
            return f"tier: neutral\ntone: plain\ndecided: {a}/{s}/{g}/{n}\nthem: «deal then»"
        for t, say in ((turn("counter", "sell", "rope", 2), ["Make it worth my while and it is yours."]),
                       (turn("counter", "sell", "torch", 1), ["A touch more and the torch is yours."]),
                       (turn("counter", "sell", "rope", 2), ["Come a bit nearer and it is yours."]),
                       (turn("counter", "sell", "rope", 2), ["Meet me halfway and it is yours."]),
                       (turn("counter", "sell", "rope", 2), ["Meet me a little nearer and it is yours."]),
                       (turn("accept", "buy", "hide", 2), ["Those hides are yours to sell me."]),
                       (turn("accept", "buy", "hide", 2), ["Those hides are yours to sell."])):
            self.assertEqual(tg.reply_faults(t, "warm", say), [], (t, say))
        for t, say in ((turn("counter", "sell", "rope", 2), ["Done, it is yours."]),
                       (turn("counter", "sell", "egg", 2), ["Those eggs are yours."]),
                       (turn("offer", "sell", "egg", 2), ["Those eggs are yours."])):
            self.assertIn("closes the deal", tg.reply_faults(t, "warm", say), (t, say))
        self.assertIn("swapped direction",
                      tg.reply_faults(turn("accept", "buy", "hide", 2), "glad", ["Of course, take them."]))

    def test_yours_exemption_is_counter_ask_only(self):
        def turn(a, s, g, n):
            return f"tier: neutral\ntone: plain\ndecided: {a}/{s}/{g}/{n}\nthem: «deal then»"
        for say in (["Make it worth my while and it is yours."],
                    ["A touch more and the torch is yours."],
                    ["Come a bit nearer and it is yours."],
                    ["Meet me halfway and it is yours."],
                    ["A little more and it is yours."],
                    ["A bit nearer and it is yours."],
                    ["Come up a touch higher and it is yours."],
                    ["Meet me a bit closer and it is yours."],
                    ["Add a little more and it is yours."],
                    ["Give me five more and it is yours."],
                    ["Make it worth my while, if it is yours."]):
            t = turn("counter", "sell", "rope", 5 if "five" in say[0] else 2)
            self.assertEqual(tg.reply_faults(t, "warm", say), [], (t, say))
        for a in ("counter", "offer"):
            for say in (["It is a bit worn and it is yours."],
                        ["Come on and it is yours."],
                        ["I give in and it is yours."],
                        ["You met me halfway and it is yours."],
                        ["That is better, and it is yours."],
                        ["Worth more, but fine, and it is yours."],
                        ["Make it worth my while and it is yours."] if a == "offer" else ["Done, it is yours."]):
                self.assertIn("closes the deal", tg.reply_faults(turn(a, "sell", "rope", 2), "warm", say), (a, say))
        faults = tg.reply_faults(turn("counter", "sell", "rope", 2), "warm", ["Give me five coins more, and it is yours."])
        self.assertIn("coin or price word", faults)
        self.assertIn("number not the decided count", faults)
        self.assertNotIn("closes the deal", faults)

    def test_take_subject(self):
        sell = "tier: neutral\ntone: plain\ndecided: accept/sell/torch/4\nthem: «deal then»"
        buy = "tier: neutral\ntone: plain\ndecided: accept/buy/feather/12\nthem: «deal then»"
        for say in (["I'll gladly take those torches."], ["I will happily take them."],
                    ["Let me take those torches."], ["I can take those torches."],
                    ["I'd take those torches."]):
            self.assertIn("swapped direction", tg.reply_faults(sell, "glad", say), say)
        for say in (["You'll take good care of them."], ["I hope you'll take care out there."],
                    ["You will take the road safely."], ["Ready for you to take."],
                    ["All wrapped for you to take."], ["Good torches to take with you."],
                    ["They are yours now to take."]):
            self.assertEqual(tg.reply_faults(sell, "glad", say), [], say)
        for say in (["Feel free to take them."], ["You are welcome to take them."],
                    ["Ready for you to take them."]):
            self.assertIn("swapped direction", tg.reply_faults(buy, "glad", say), say)
        for say in (["Glad to take them."], ["Happy to take them."]):
            self.assertEqual(tg.reply_faults(buy, "glad", say), [], say)

    def test_take_more_forms(self):
        sell = "tier: neutral\ntone: plain\ndecided: accept/sell/torch/4\nthem: «deal then»"
        for say in (["I would take those torches."], ["I am going to take those torches."],
                    ["I want to take those torches."], ["We will take those torches."],
                    ["I will very happily take them."]):
            self.assertIn("swapped direction", tg.reply_faults(sell, "glad", say), say)
        for say in (["I'll take care of them."], ["I will take good care of you."]):
            self.assertEqual(tg.reply_faults(sell, "glad", say), [], say)

    def test_prompt_differences_history(self):
        hist = [{"d": "them: «earlier»", "reply": "chat calm\nxray\n-\n"}]
        e = ex("xray", "one")
        e["id"] = "x"
        e["system"] = "sys"
        e["history"] = hist
        self.assertEqual(tg.prompt_differences([e], {"x": ("sys", e["d"], hist)}), 0)  # matching 3-tuple history
        self.assertEqual(tg.prompt_differences([e], {"x": ("sys", e["d"], [])}), 1)  # wrong history
        self.assertEqual(tg.prompt_differences([e], {"x": ("sys", e["d"])}), 1)  # 2-tuple means history []
        e2 = ex("xray", "one")
        e2["id"] = "x"
        e2["system"] = "sys"
        self.assertEqual(tg.prompt_differences([e2], {"x": ("sys", e2["d"])}), 0)  # no history on either side
        self.assertEqual(tg.prompt_differences([e2], {"x": {"system": "sys", "user": e2["d"], "history": []}}), 0)  # dict form
        self.assertEqual(tg.prompt_differences([e], {"x": {"system": "sys", "user": e["d"], "history": hist}}), 0)

    def test_generator_rows_are_warnings(self):
        w = tg.generator_warnings({"reject_by_rule": {"V13": 10.4}, "exact_dup_before_dedupe": 3.9})
        self.assertEqual([x[3] for x in w], [False, False])


if __name__ == "__main__":
    unittest.main()
