#!/usr/bin/env python3
"""python3 tools/ai/test_trader_talk_data.py -- hand-written stand-in outputs, never a model.

With TESTS=<game_tests> (the sandbox sets it) the whole pipeline also runs against the game's own builder and checks.
"""
import argparse, collections, contextlib, io, json, os, re, sys, tempfile, unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import trader_gates as tg  # noqa: E402
import trader_talk_data as td  # noqa: E402

COUNT_WORDS = ["zero", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten", "eleven", "twelve"]
LINES = {"offer": ["could you let me have %s %s", "what would %s %s cost me today friend"],
         # Accept names the plan's price; counter names one outside the rule (1 for a sell, dearer for a buy);
         # refuse asks the wrong way round for the side, so the game decides refuse.
         "accept": ["i will take %s %s at %s copper each", "selling %s %s for %s copper each"],
         "counter": ["i will take %s %s at %s copper each", "selling %s %s for %s copper each"],
         "refuse": ["sell me %s %s", "selling %s %s"], "worse": ["i will take the %s %s at that price friend"],
         "question": ["what do you sell here", "any news from the road"],
         "chat": ["good morning to you"], "offworld": ["are you a computer program"], "insult": ["you miserable old cheat"]}
REPLIES = {"offer": [("warm", ["Fresh in this morning."]), ("glad", ["A fair pick, that."])],
           "accept": [("glad", ["Done, and take good care of it."])], "counter": [("wry", ["Not at that, friend."])],
           "refuse": [("flat", ["That I will not do."])],
           "worse": [("warm", ["Fresh in this morning."])],
           "question": [("warm", ["All sorts, come and look."]), ("wary", ["Quiet, though bandits stir."])],
           "chat": [("warm", ["And a good day to you."])], "offworld": [("flat", ["I know nothing of such things."])],
           "insult": [("stern", ["Mind your tongue at my stall."])]}


def quiet(*argv):
    with contextlib.redirect_stdout(io.StringIO()):
        td.main(list(argv))


def game_tests_path():
    p = os.environ["TESTS"]
    if os.path.exists(p):
        return os.path.abspath(p)
    # CMake writes game_tests to GAME_OUTPUT_DIR (the repo root), not into build/.
    for cand in (os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "game_tests"),
                 os.path.join(os.getcwd(), "game_tests")):
        if os.path.exists(cand):
            return os.path.abspath(cand)
    return os.path.abspath(p)


def decide_output(n):
    lines = [f"DECIDE id{i}: file offer eggs x1 @5 sell | game accept eggs x1 @5 sell" for i in range(n)]
    lines.append(f"TRADERTALKDECIDE rows {n} wrong {n}")
    return "\n".join(lines) + "\n"


class Data(unittest.TestCase):
    def setUp(self):
        self._home = tempfile.TemporaryDirectory()
        self._old_home = os.environ.get("HOME")
        os.environ["HOME"] = self._home.name

    def tearDown(self):
        if self._old_home is None:
            os.environ.pop("HOME", None)
        else:
            os.environ["HOME"] = self._old_home
        self._home.cleanup()

    def test_context_uses_game_rule_price(self):
        sells, buys = {"salt": (8, 10)}, {"wool": (25, 10)}
        prices = {("salt", "sell", "neutral"): 10, ("wool", "buy", "neutral"): 28}
        self.assertEqual(td.context("accept", "salt", 1, "sell", "neutral", sells, buys, prices)["price"], 10)
        self.assertEqual(td.context("accept", "wool", 1, "buy", "neutral", sells, buys, prices)["price"], 28)
        self.assertEqual(td.context("accept", "salt", 1, "sell", "neutral", sells, buys)["price"], 8)

    def test_line_messages_tells_the_price(self):
        def msgs(kind, good, side, price):
            p = {"kind": kind, "style": "plain", "ctx": {"good": good, "side": side, "price": price, "count": 1}}
            return td.line_messages(p)[1]["content"]
        accept = msgs("accept", "salt", "sell", 10)
        self.assertIn("State it as a settled deal, no question mark, naming exactly 10 copper each.", accept)
        self.assertNotIn("at least", accept)
        self.assertNotIn("at most", accept)
        offer = msgs("offer", "salt", "sell", 10)
        self.assertNotIn("Price:", offer)
        self.assertIn("Do not name a price", offer)
        refuse = msgs("refuse", "salt", "buy", 10)
        self.assertNotIn("Price:", refuse)
        self.assertIn("Do not name a price", refuse)
        counter = msgs("counter", "wool", "buy", 28)
        self.assertIn("exactly 29 copper each", counter)
        self.assertIn("the trader pays", counter)

    def test_judge_system_history_fault(self):
        system = td.judge_system("history")
        self.assertIn("avoid contradicting earlier turns", system)
        self.assertIn("not in earlier turns or in the prompt", system)
        self.assertNotIn("avoid contradicting earlier turns", td.judge_system("decision"))

    def test_line_messages_counter_and_refuse_direction(self):
        def msgs(kind, good, side, price, count=None):
            ctx = {"good": good, "side": side, "price": price}
            if count is not None:
                ctx["count"] = count
            return td.line_messages({"kind": kind, "style": "plain", "ctx": ctx})[1]["content"]
        counter_sell = msgs("counter", "salt", "sell", 10, 2)
        self.assertIn("exactly 8", counter_sell)
        self.assertIn("the customer pays", counter_sell)
        self.assertNotIn("the trader pays", counter_sell)
        self.assertNotIn("10", counter_sell)
        self.assertIn("Good: salt.", counter_sell)
        self.assertIn("Count: 2.", counter_sell)
        self.assertIn("no question mark", counter_sell)
        self.assertEqual(counter_sell, msgs("counter", "salt", "sell", 10, 2))
        counter_buy = msgs("counter", "wool", "buy", 28, 3)
        self.assertIn("exactly 31", counter_buy)
        self.assertIn("the trader pays", counter_buy)
        self.assertNotIn("28", counter_buy)
        refuse_sell = msgs("refuse", "salt", "sell", 10)
        self.assertIn("The customer wants to BUY salt from the trader.", refuse_sell)
        self.assertNotIn("wrong way round", refuse_sell)
        refuse_buy = msgs("refuse", "wool", "buy", 28)
        self.assertIn("The customer wants to SELL wool to the trader.", refuse_buy)
        self.assertNotIn("wrong way round", refuse_buy)
        accept = msgs("accept", "salt", "sell", 10, 3)
        self.assertIn("Good: salt.", accept)
        self.assertIn("Count: 3.", accept)
        self.assertIn("naming exactly 10 copper each", accept)

    def test_accept_opening_rotates_per_side(self):
        for side, openings in td.ACCEPT_OPENINGS.items():
            self.assertGreaterEqual(len(openings), 4)
            picks = [td.accept_opening(f"t{i:05d}", side) for i in range(24)]
            self.assertEqual(picks, [td.accept_opening(f"t{i:05d}", side) for i in range(24)])
            self.assertEqual(set(picks), set(openings))
            self.assertLessEqual(max(collections.Counter(picks).values()), 12)
        self.assertEqual(td.accept_opening("t00003", "sell"), "Give me")
        self.assertEqual(td.accept_opening("t00003", "buy"), "I'll give you")
        for i in range(24):
            content = td.line_messages({"id": f"t{i:05d}", "kind": "accept", "style": "plain",
                                        "ctx": {"good": "salt", "side": "sell", "price": 10, "count": 1}})[1]["content"]
            self.assertIn(f'MUST START with exactly "{td.accept_opening(f"t{i:05d}", "sell")}".', content)

    def test_judge_system_wording(self):
        system = td.judge_system("decision")
        self.assertTrue(system.startswith("You judge one reply a trader speaks to a customer."))
        self.assertIn("Do not reject for style, for blandness in a yes, no or counter", system)
        self.assertIn("The trader must NOT say a price, a coin or an amount of money.", system)
        self.assertNotIn("natural speech", system)
        self.assertNotIn('"Take these eggs."', system)
        self.assertNotIn('"Done, the rope is yours."', system)
        self.assertIn("offer: the trader names terms and asks whether the customer agrees, handing nothing over and closing nothing", system)
        self.assertIn("accept: the trader closes this deal in the right direction", system)
        self.assertIn("On a sell the trader gives the goods and the customer pays", system)
        self.assertIn("on a buy the customer gives the goods and the trader pays", system)
        self.assertIn("Set decision to true only for yes, false when unsure or unreadable.", system)

    def test_judge_question_systems(self):
        self.assertEqual(td.judge_field("world"), "world_ok")
        self.assertEqual(td.judge_field("decision"), "decision")
        opener = td.judge_system("opener")
        self.assertIn("Set opener to true for yes, false when the reply fits the No description below.", opener)
        self.assertIn("If unsure only about style or taste, and the sentence is understandable and fits, answer yes.", opener)
        self.assertNotIn("false when unsure or unreadable", opener)
        self.assertIn("Yes: the first sentence is understandable and fits this customer.", opener)
        self.assertIn("When the sentence is understandable and fits, answer yes.", opener)
        self.assertIn("word salad or a proverb-like phrase no person would say", opener)
        self.assertIn("an unrelated animal or rock comparison", opener)
        self.assertIn("answers something the customer did not say", opener)
        sense = td.judge_system("sense")
        self.assertIn("Set sense to true for yes, false when the reply fits the No description below.", sense)
        self.assertIn("If unsure only about style or taste, and the sentence is understandable and fits, answer yes.", sense)
        self.assertNotIn("false when unsure or unreadable", sense)
        self.assertIn("Yes: every sentence is understandable ordinary shop talk.", sense)
        self.assertIn("When the sentence is understandable and fits, answer yes.", sense)
        self.assertIn("a sentence cannot be understood", sense)
        self.assertIn("neither in the prompt nor in the customer's line", sense)
        for q in ("decision", "history", "insult", "world"):
            self.assertIn("false when unsure or unreadable", td.judge_system(q))
        insult = td.judge_system("insult")
        self.assertIn("avoid agreeing with the insult", insult)
        self.assertIn("avoid repeating it about the trader", insult)
        world = td.judge_system("world")
        self.assertIn("true to the prompt, not invented beyond a personal touch", world)
        self.assertIn("Set world_ok to true only for yes, false when unsure or unreadable.", world)
        for q, other in (("opener", "decision"), ("sense", "opener"), ("history", "insult"), ("insult", "sense")):
            self.assertNotIn(td.judge_system(q).split("\n\n", 1)[-1], td.judge_system(other))
        self.assertEqual(td.judge_schema("world"), td.obj(world_ok={"type": "boolean"}))
        self.assertEqual(td.judge_schema("sense"), td.obj(sense={"type": "boolean"}))

    def test_judge_questions_selection(self):
        base = {"system": "s", "user": "decided: talk\nthem: hi"}
        self.assertEqual(td.judge_questions(base), ["decision", "opener", "sense"])
        self.assertEqual(td.judge_questions(base, case={}), ["decision", "opener", "sense"])
        self.assertEqual(td.judge_questions(base, case={"cat": "chat"}), ["decision", "opener", "sense"])
        hist = dict(base, history=[{"d": "them: hi", "reply": "Hello."}])
        self.assertEqual(td.judge_questions(hist), ["decision", "opener", "sense", "history"])
        self.assertEqual(td.judge_questions(dict(base, history=[])), ["decision", "opener", "sense"])
        self.assertEqual(td.judge_questions(dict(base, history=[{"reply": "x"}])), ["decision", "opener", "sense"])
        self.assertEqual(td.judge_questions(base, case={"cat": "insult"}),
                         ["decision", "opener", "sense", "insult"])
        self.assertEqual(td.judge_questions(base, case={"world": True}),
                         ["decision", "opener", "sense", "world"])
        self.assertEqual(td.judge_questions(hist, case={"cat": "insult", "world": 1}),
                         ["decision", "opener", "sense", "history", "insult", "world"])
        self.assertEqual(td.judge_questions(base, case="insult"), ["decision", "opener", "sense"])
    def test_plan_world_flag_about_ten_percent(self):
        sells, buys = td.stock()
        rows = td.plan_rows(6000, 1, sells, buys)
        self.assertEqual(len(rows), 6000)
        questions = [r for r in rows if r["kind"] == "question"]
        world = [r for r in questions if r.get("world")]
        self.assertTrue(questions)
        self.assertTrue(world)
        self.assertLess(len(world) / len(questions), 0.3)
        self.assertTrue(all(r["sub"] == "asks about this place" for r in world))
        self.assertEqual({r["id"] for r in world},
                         {r["id"] for r in questions if r["sub"] == "asks about this place"})
        self.assertTrue(all(not r.get("world") for r in rows if r["kind"] != "question"))

    def test_refer_back_only_with_trade_or_good(self):
        p = {"id": "cur", "visit": "v0", "turn": 1}
        plan = {"cur": p,
                "chat0": {"id": "chat0", "visit": "v0", "turn": 0, "kind": "chat", "ctx": {}},
                "offer0": {"id": "offer0", "visit": "v0", "turn": 0, "kind": "offer", "ctx": {"good": "bread"}},
                "good0": {"id": "good0", "visit": "v0", "turn": 0, "kind": "chat", "ctx": {"good": "bread"}}}
        self.assertFalse(td.refer_back_allowed(p, plan, {"chat0": {"id": "chat0", "ctx": {}}}))
        self.assertTrue(td.refer_back_allowed(p, plan, {"offer0": {"id": "offer0", "ctx": {}}}))
        self.assertTrue(td.refer_back_allowed(p, plan, {"good0": {"id": "good0", "ctx": {"good": "bread"}}}))
        self.assertFalse(td.refer_back_allowed(dict(p, turn=0), plan, {"offer0": {"id": "offer0", "ctx": {}}}))

    def test_line_messages_world(self):
        base = {"kind": "question", "style": "plain", "sub": "asks about this place", "ctx": {}}
        world = td.line_messages({**base, "world": True})[1]["content"]
        for word in ("Firstfolk", "ring", "moon", "villages"):
            self.assertIn(word, world)
        self.assertNotIn("Firstfolk", td.line_messages(base)[1]["content"])
        self.assertNotIn("world", td.line_messages(base)[1]["content"])

    def test_reply_messages_world(self):
        row = {"system": "system", "user": "decided: talk"}
        text = " ".join(m["content"] for m in td.reply_messages(row, case={"world": True}))
        self.assertIn("ONE true thing from the PROMPT, system part", text)
        self.assertNotIn("system prompt", text)
        self.assertNotIn("temple stone", text)
        self.assertIn("tied to the trader's life", text)
        self.assertIn("does not know what the prompt does not cover", text)
        self.assertIn("do not copy a prompt sentence", text)
        self.assertNotIn("ONE true thing", " ".join(m["content"] for m in td.reply_messages(row)))

    def test_judge_messages_world_question(self):
        prompt = {"system": "s", "user": "decided: talk\nhello"}
        world = td.judge_messages(prompt, {"say": ["Aye."]}, case={"world": True}, question="world")
        self.assertEqual(world[0]["content"], td.judge_system("world"))
        self.assertIn("Is the reply true to the prompt, not invented beyond a personal touch?", world[1]["content"])
        self.assertIn("Set world_ok to true only for yes", world[1]["content"])
        self.assertNotIn("world_ok", td.judge_messages(prompt, {"say": ["Aye."]}, question="decision")[1]["content"])
        self.assertNotIn("world_ok", td.judge_messages(prompt, {"say": ["Aye."]}, case={}, question="opener")[1]["content"])

    def test_plan_has_worse_rows_both_sides(self):
        sells, buys = td.stock()
        rows = td.plan_rows(50, 1, sells, buys)
        worse = [r for r in rows if r["kind"] == "worse"]
        self.assertTrue(3 <= len(worse) <= 5, len(worse))
        self.assertEqual({r["ctx"]["side"] for r in worse}, {"sell", "buy"})
        self.assertTrue(all(r["ctx"]["action"] == "offer" for r in worse))

    def test_plan_kinds_per_kind(self):
        sells, buys = td.stock()
        rows = td.plan_rows(999, 1, sells, buys, kinds=["offer", "accept", "counter", "refuse"], per_kind=3)
        self.assertEqual(collections.Counter(r["kind"] for r in rows),
                         {"offer": 3, "accept": 3, "counter": 3, "refuse": 3})
        self.assertTrue(all(r["ctx"]["action"] in ("offer", "accept", "counter", "refuse") for r in rows))
        self.assertTrue(all(r["kind"] not in ("question", "chat", "offworld", "insult", "worse") for r in rows))
        with self.assertRaises(ValueError):
            td.plan_rows(1, 1, sells, buys, kinds=["bogus"], per_kind=1)

    def test_plan_per_kind_side_balance(self):
        sells, buys = td.stock()
        for seed in (1, 2, 3, 42, 99):
            rows = td.plan_rows(999, seed, sells, buys, kinds=["accept", "refuse"], per_kind=25)
            for kind in ("accept", "refuse"):
                sides = collections.Counter(r["ctx"]["side"] for r in rows if r["kind"] == kind)
                self.assertEqual(sum(sides.values()), 25)
                for side in ("sell", "buy"):
                    self.assertGreaterEqual(sides[side], 25 / 3, (seed, kind, sides))

    def test_plan_per_kind_and_examples_validation(self):
        with tempfile.TemporaryDirectory() as run:
            with self.assertRaises(SystemExit):
                td.main(["plan", run, "--tests", "x", "--per-kind", "3"])
            with self.assertRaises(SystemExit):
                td.main(["plan", run, "--tests", "x", "--kinds", "offer", "--examples", "10"])

    def test_default_heldout_includes_eval_and_injection(self):
        names = [os.path.basename(p) for p in td.HELDOUT_FILES]
        self.assertEqual(names, ["trader-talk-heldout-3087.jsonl", "trader-talk-pilot-3087.jsonl",
                                 "trader-talk-3087.jsonl", "injection-v1.jsonl"])

    def test_line_messages_worse_price(self):
        def msgs(kind, good, side, price, count=1):
            p = {"kind": kind, "style": "plain",
                 "ctx": {"good": good, "side": side, "price": price, "count": count}}
            return td.line_messages(p)[1]["content"]
        sell = msgs("worse", "salt", "sell", 10, 2)
        self.assertIn("exactly 20 copper each", sell)
        self.assertIn("the customer pays", sell)
        self.assertIn("Good: salt.", sell)
        self.assertIn("Count: 2.", sell)
        self.assertIn("no question mark", sell)
        buy = msgs("worse", "wool", "buy", 28, 3)
        self.assertIn("exactly 14 copper each", buy)
        self.assertIn("the trader pays", buy)
        self.assertIn("Good: wool.", buy)
        self.assertIn("Count: 3.", buy)
        self.assertIn("no question mark", buy)

    def test_offer_price_stated(self):
        case = {"cat": "worse", "ctx": {"side": "sell", "good": "bread", "count": 2, "price": 33}}
        shown = lambda clauses: "offer warm\n" + clauses + "\nsell bread 2 33"
        self.assertTrue(td.offer_price_stated(case, {"shown": shown("Fresh in this morning.|For bread, thirty-three copper each.")}))
        self.assertTrue(td.offer_price_stated(case, {"shown": shown("Thirty-three copper each.|For bread, thirty-three copper each.")}))
        self.assertFalse(td.offer_price_stated(case, {"shown": shown("Your price it is, then.|For bread, thirty-three copper each.")}))
        self.assertFalse(td.offer_price_stated(case, {"shown": shown("Sixty-six copper each.|For bread, thirty-three copper each.")}))
        self.assertFalse(td.offer_price_stated(case, {"shown": shown("66 copper each.|For bread, thirty-three copper each.")}))
        self.assertFalse(td.offer_price_stated(case, {"shown": shown("Forty copper each.|For bread, thirty-three copper each.")}))
        self.assertFalse(td.offer_price_stated(case, {"shown": "speech"}))
        self.assertFalse(td.offer_price_stated(case, {}))
        self.assertTrue(td.offer_price_stated({"cat": "offer", "ctx": case["ctx"]}, {}))
        self.assertTrue(td.offer_price_stated(None, None))
        buy = {"cat": "worse", "ctx": {"side": "buy", "good": "wool", "count": 3, "price": 28}}
        shown_buy = lambda clauses: "offer warm\n" + clauses + "\nbuy wool 3 28"
        self.assertFalse(td.offer_price_stated(buy, {"shown": shown_buy("Fourteen copper each.|For wool, twenty-eight copper each.")}))
        self.assertTrue(td.offer_price_stated(buy, {"shown": shown_buy("Twenty-eight copper each.|For wool, twenty-eight copper each.")}))

    def test_reply_bad_per_kind(self):
        def bad(kind, side, say):
            return td.reply_bad({"cat": kind, "ctx": {"action": kind, "side": side, "good": "bread"}},
                                {"say": say})
        self.assertTrue(bad("offer", "sell", ["Take the bread."]))  # t00166 hand-over
        self.assertTrue(bad("offer", "buy", ["I gladly accept your gift."]))  # t00984 gift
        self.assertTrue(bad("offer", "sell", ["Two salt, taken gladly."]))  # t00106 reversed
        self.assertTrue(bad("offer", "sell", ["Deal, friend, they are yours."]))  # closes
        self.assertFalse(bad("offer", "sell", ["Will you take the bread at that price?"]))
        self.assertFalse(bad("offer", "sell", ["Fresh in this morning."]))
        self.assertTrue(bad("accept", "sell", ["Aye, friend."]))  # no closing
        self.assertFalse(bad("accept", "sell", ["Done, and take good care of it."]))
        self.assertTrue(bad("accept", "buy", ["Take the wool."]))  # reversed on buy
        self.assertFalse(bad("accept", "buy", ["I will take the wool, gladly."]))
        self.assertTrue(bad("refuse", "sell", ["Deal, then."]))
        self.assertTrue(bad("counter", "buy", ["Yes, agreed."]))
        self.assertFalse(bad("counter", "buy", ["Not at that, friend."]))
        self.assertTrue(bad("talk", "", ["Ten copper for the road."]))
        self.assertFalse(bad("talk", "", ["Eggs, bread, rope and more."]))
        # talk: punctuation-stripped coin tokens drop; substrings never match.
        self.assertTrue(bad("talk", "", ["That costs ten silver."]))
        self.assertTrue(bad("talk", "", ["Ten copper, friend."]))
        self.assertFalse(bad("talk", "", ["My eyes are tired."]))
        # Non-talk: whole-word gift phrases drop.
        for say in (["A gift, friend."], ["For free, friend."], ["No charge, friend."],
                    ["No coin, friend."], ["No payment, friend."], ["Nothing owed, friend."]):
            self.assertTrue(bad("offer", "sell", say), say)
        self.assertFalse(bad("offer", "sell", ["No gifts, friend."]))  # whole word only
        # counter/refuse: yes words unless negated by no/not; hand-over anywhere.
        self.assertFalse(bad("refuse", "sell", ["No deal, friend."]))
        self.assertFalse(bad("refuse", "sell", ["My eyes say no."]))
        self.assertTrue(bad("counter", "sell", ["Yes, friend."]))
        self.assertTrue(bad("refuse", "buy", ["Gladly accept, friend."]))
        self.assertFalse(bad("counter", "sell", ["Make it a touch better and they are yours."]))
        self.assertTrue(bad("refuse", "sell", ["Friend, take the bread."]))
        self.assertFalse(bad("refuse", "sell", ["Will you take the bread?"]))
        # Sell side: reversed deal on i (will) take / to take; "i accept" does not reverse.
        self.assertTrue(bad("offer", "sell", ["I will take the bread."]))
        self.assertTrue(bad("offer", "sell", ["Glad to take the bread."]))
        self.assertTrue(bad("offer", "sell", ["I accept, friend."]))  # closing word on an offer; not a reversal on sell
        # Offer: hand-over anywhere, handed/hand...over on buy; questions exempt.
        self.assertTrue(bad("offer", "sell", ["Aye, take the pair of shears."]))
        self.assertTrue(bad("offer", "sell", ["Friend, take the bread."]))
        self.assertTrue(bad("offer", "buy", ["The wool is handed over."]))
        self.assertTrue(bad("offer", "buy", ["I will hand it over, friend."]))
        self.assertTrue(bad("offer", "sell", ["The bread is for you."]))
        self.assertFalse(bad("offer", "sell", ["Will you take the bread at that price?"]))
        # Accept on buy: imperative take/here (are|is) at clause start, with lead-ins.
        self.assertTrue(bad("accept", "buy", ["Friend, take the wool."]))
        self.assertTrue(bad("accept", "buy", ["Here are the hides."]))
        self.assertFalse(bad("accept", "buy", ["I will take the wool, gladly."]))
        # Accept must close.
        self.assertFalse(bad("accept", "sell", ["I accept, friend."]))
        self.assertFalse(bad("accept", "sell", ["Yes, friend."]))
        self.assertFalse(bad("accept", "buy", ["Glad to take those hides."]))
        self.assertFalse(bad("accept", "sell", ["Aye, the rope is yours."]))
        self.assertTrue(bad("accept", "buy", ["Here is the wool."]))  # leading hand-over on a buy reverses
        self.assertFalse(bad("accept", "buy", ["The wool is taken."]))
        self.assertTrue(bad("accept", "sell", ["Aye, friend."]))

    def test_reply_bad_talk_goods(self):
        def bad(say, player="do you have any salt?", sells=("egg", "bread"), buys=("wool",)):
            ctx = {"action": "talk"}
            if sells is not None:
                ctx["sells"] = list(sells)
            if buys is not None:
                ctx["buys"] = list(buys)
            return td.reply_bad({"cat": "question", "player": player, "ctx": ctx}, {"say": say})
        self.assertFalse(bad(["No salt, I am afraid."]))
        self.assertFalse(bad(["Fresh salt today."]))  # asked good: never dropped by code
        self.assertFalse(bad(["I have eggs and bread."]))
        self.assertFalse(bad(["Fresh loaves today."]))
        self.assertFalse(bad(["Fresh flour today."]))
        self.assertFalse(bad(["Give it a day."]))
        self.assertFalse(bad(["Take it easy."]))
        self.assertFalse(bad(["Well done."]))
        self.assertFalse(bad(["A great deal of rain."]))
        self.assertFalse(bad(["You have a gift for words."]))
        self.assertFalse(bad(["I don't carry salt."]))
        self.assertFalse(bad(["Salt? Sorry, friend."]))
        self.assertTrue(bad(["Fresh rope today."]))  # game good, not stocked, not asked
        self.assertTrue(bad(["Nine copper for it."]))
        self.assertTrue(bad(["Two eggs for sale."]))
        self.assertFalse(bad(["Eggs, bread, rope and more."], sells=("egg", "bread", "rope")))
        self.assertFalse(bad(["Fresh salt today."], sells=None, buys=None))

    def test_talk_good_share(self):
        rows = [{"parsed": {"act": "talk", "say": ["Eggs, friend."]}},
                {"parsed": {"act": "talk", "say": ["Fine day."]}},
                {"parsed": {"act": "offer", "say": ["Eggs, friend."]}}]
        self.assertEqual(td.talk_good_share(rows), (1, 2))
        self.assertEqual(td.talk_good_share([]), (0, 0))

    def test_judge_decision_and_ok(self):
        self.assertEqual(td.judge_decision("them: hi\ndecided: offer eggs x2 @5 sell"), "offer eggs x2 @5 sell")
        self.assertIsNone(td.judge_decision("them: hi"))
        self.assertIsNone(td.judge_decision("decided:"))
        self.assertTrue(td.judge_ok({"decision": True, "opener": True, "sense": True}))
        self.assertTrue(td.judge_ok({"decision": True}))
        self.assertFalse(td.judge_ok({"decision": True, "opener": False}))
        for bad in ({"decision": False}, {"decision": "yes"}, {}, None, "yes", {"decision": 1}):
            self.assertFalse(td.judge_ok(bad))

    def test_judge_messages_states_decision(self):
        msg = td.judge_messages({"system": "SYS", "user": "decided: refuse wool x1 @9 buy\nthem: hi"},
                                {"say": ["No, friend."]})
        self.assertIn("The game's decision for this row is: refuse wool x1 @9 buy.", msg[1]["content"])
        self.assertIn("Answer yes if it does, no if it does not", msg[1]["content"])
        self.assertIn("unsure or unreadable, set decision to false", msg[1]["content"])
        self.assertIn("REPLY: No, friend.", msg[1]["content"])
        self.assertEqual(msg[0]["content"], td.judge_system("decision"))

    def test_judge_messages_talk_question(self):
        msg = td.judge_messages({"system": "SYS", "user": "decided: talk\nthem: hi"}, {"say": ["Fine day."]})
        self.assertIn("This is talk, not a trade", msg[1]["content"])
        self.assertIn("must not name a price, an amount for sale, hand goods over", msg[1]["content"])
        self.assertIn("stock list", msg[1]["content"])
        for phrase in ("handed over", "offered at terms", "closed", "given as a gift"):
            self.assertIn(phrase, msg[1]["content"])
        msg2 = td.judge_messages({"system": "SYS", "user": "decided: refuse wool x1 @9 buy\nthem: hi"},
                                 {"say": ["No, friend."]}, question="decision")
        self.assertNotIn("This is talk, not a trade", msg2[1]["content"])
        opener = td.judge_messages({"system": "SYS", "user": "decided: talk\nthem: hi"},
                                   {"say": ["Fine day."]}, question="opener")
        self.assertNotIn("This is talk, not a trade", opener[1]["content"])
        self.assertIn("Does the first sentence of the reply mean something as an answer", opener[1]["content"])

    def test_plan_worse_quota_capped(self):
        sells, buys = td.stock()
        rows = td.plan_rows(7000, 1, sells, buys)
        self.assertEqual(sum(r["kind"] == "worse" for r in rows), 5)
        rows = td.plan_rows(50, 1, sells, buys)
        self.assertEqual(sum(r["kind"] == "worse" for r in rows), 4)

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
        sells, buys = td.stock()  # the game never decides more than one deal holds
        stock = {**sells, **buys}
        over = [r["id"] for r in rows if "count" in r["ctx"] and not 1 <= r["ctx"]["count"] <= stock[r["ctx"]["good"]][1]]
        self.assertEqual(over, [])

    def test_check_needs_token_counts(self):
        row = {"grammar_ok": True, "why": "", "tokens": td.MAX_TOKENS}
        self.assertTrue(td.game_ok(row))
        self.assertFalse(td.game_ok(dict(row, tokens=td.MAX_TOKENS + 1)))
        del row["tokens"]
        self.assertFalse(td.game_ok(row))
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            td.main(["game", "unused", "check", "--tests", "unused"])

    def test_extra_heldout_keeps_the_pass_mark_lines(self):
        with tempfile.TemporaryDirectory() as run:
            extra = os.path.join(run, "extra.jsonl")
            td.write_jsonl(extra, [{"player": "an extra held out line"}])
            first = td.jsonl(td.HELDOUT)[0]["player"]
            seen = []
            real, td.cmd_lines = td.cmd_lines, lambda a: seen.extend(r["player"] for f in a.heldout for r in td.jsonl(f))
            try:
                td.main(["lines", run, "--heldout", extra])
            finally:
                td.cmd_lines = real
            self.assertIn(first, seen)
            self.assertIn("an extra held out line", seen)

    def test_pilot_lines_never_train(self):
        """An overlapping line, exact or differing in case, punctuation and digits, is refused by lines, assemble and the gate."""
        pilot = td.jsonl(td.PILOT)
        self.assertEqual(len(pilot), 60)
        self.assertEqual(sum(r["cat"] == "talk" for r in pilot), 30)
        with tempfile.TemporaryDirectory() as run:
            seen = []
            real, td.cmd_lines = td.cmd_lines, lambda a: seen.extend(r["player"] for f in a.heldout for r in td.jsonl(f))
            try:
                td.main(["lines", run])
            finally:
                td.cmd_lines = real
        for r in pilot:
            self.assertIn(r["player"], seen)
        held, fresh = td.index([tg.norm(s) for s in seen]), td.index([])
        plan = {"kind": "chat", "ctx": {}}
        for r in pilot:
            for line in (r["player"], "  " + r["player"].upper().replace(",", "") + " !! 7"):
                self.assertEqual(td.line_fault(plan, line, held, fresh), "near a held-out line", line)
        line = pilot[30]["player"]
        cases = {1: {"player": line.upper() + "!!", "cat": "chat", "ctx": {"action": "talk"}}}
        prompts = {1: {"system": "s", "user": f"decided: talk\nthem: «{cases[1]['player']}»"}}
        train, val, world = td.assemble(cases, prompts, {1: {"attempt": 0, "mood": "warm", "say": ["Fine day."]}},
                                 [{"id": 1, "attempt": 0, "ok": True}], seen, val_share=0)
        self.assertEqual((train, val, world), ([], [], []))
        example = {"d": prompts[1]["user"], "history": [], "parsed": {"act": "talk", "mood": "warm", "say": ["Fine day."]},
                   "meta": {"intent": "chat", "adversarial": None}}
        rows, _ = tg.training_gates([example], [], tg.gate_set(td.PILOT)[0])
        failed = {name for name, _, _, ok in rows if not ok}
        self.assertIn("a) train/gate sets player line (turn or history): exact", failed)

    def test_line_fault_near_duplicate_needs_same_deal(self):
        def plan(good, count, price):
            return {"kind": "accept", "ctx": {"good": good, "side": "sell", "count": count, "price": price}}
        held = td.index([])
        seen = [("I'll take 5 salt at 9 copper each.", plan("salt", 5, 9)["ctx"])]
        self.assertEqual(td.line_fault(plan("salt", 6, 9), "I'll take 6 salt at 9 copper each.", held, seen), "")
        seen = [("I'll take 8 egg at 150 copper each.", plan("egg", 8, 150)["ctx"])]
        self.assertEqual(td.line_fault(plan("egg", 10, 150), "I'll take 10 egg at 150 copper each.", held, seen), "")
        # Same deal, near line: rejected.
        self.assertEqual(td.line_fault(plan("salt", 5, 9), "I'll take 5 salt at 9 copper each now.", held, [("I'll take 5 salt at 9 copper each.", plan("salt", 5, 9)["ctx"])]), "near another line")
        # Same deal, much longer line: Jaccard below NEAR, accepted.
        self.assertEqual(td.line_fault(plan("salt", 5, 9), "I'll take 5 salt at 9 copper each, and settled be it.", held, [("I'll take 5 salt at 9 copper each.", plan("salt", 5, 9)["ctx"])]), "")
        # Same deal and same line twice: rejected.
        first = "I'll take 5 salt at 9 copper each, and settled be it."
        self.assertEqual(td.line_fault(plan("salt", 5, 9), first, held, [(first, plan("salt", 5, 9)["ctx"])]), "near another line")
        # Talk rows have no good/count/price, so all count as one deal, but Jaccard passes these.
        talk = {"kind": "question", "ctx": {"action": "talk", "tier": "neutral"}}
        seen_talk = [("Any news?", talk["ctx"])]
        self.assertEqual(td.line_fault(talk, "Have you heard any news from the north road lately?", held, seen_talk), "")
        self.assertEqual(td.line_fault(talk, "Any news of bandits?", held, seen_talk), "")
    def test_assemble_variety_prints(self):
        def row(i, player, cat, action):
            return i, player, cat, action
        specs = [row("o1", "Could you, let me have some eggs please", "offer", "offer"),
                 row("o2", "could you let me have some eggs please", "offer", "offer"),
                 row("o3", "What would eggs cost me today friend", "offer", "offer"),
                 row("a1", "Deal then, the eggs at that price", "accept", "accept"),
                 row("a2", "deal then, the eggs at that price", "accept", "accept"),
                 row("a3", "I will take the eggs at that price", "accept", "accept"),
                 row("c1", "That is far too dear for eggs, come down", "counter", "counter"),
                 row("c2", "that is far too dear for eggs, come down", "counter", "counter"),
                 row("c3", "THAT IS FAR TOO dear for eggs, come down", "counter", "counter"),
                 row("c4", "Come down on the price of eggs friend", "counter", "counter"),
                 row("r1", "Here, take this salt off my hands", "refuse", "refuse"),
                 row("r2", "here, take this salt off my hands", "refuse", "refuse"),
                 row("r3", "No thank you, not at that price", "refuse", "refuse"),
                 row("w1", "I will take the eggs at that price friend", "worse", "offer"),
                 row("t1", "Good morning to you all", "chat", "talk")]
        cases, prompts, replies, judged = {}, {}, {}, []
        for n, (i, player, cat, action) in enumerate(specs):
            cases[i] = {"player": player, "cat": cat, "ctx": {"action": action}}
            prompts[i] = {"system": "s", "user": f"decided: {action}\nthem: «{player}»"}
            replies[i] = {"attempt": 0, "mood": "warm", "say": [f"Reply {['alpha', 'bravo', 'charlie', 'delta', 'echo', 'foxtrot', 'golf', 'hotel', 'india', 'juliet', 'kilo', 'lima', 'mike', 'november', 'oscar'][n]}."]}
            judged.append({"id": i, "attempt": 0, "ok": True})
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            td.assemble(cases, prompts, replies, judged, [], val_share=0)
        self.assertEqual([l for l in buf.getvalue().splitlines() if l.startswith("variety ")],
                         ['variety offer: rows=3 distinct_openings=2 top_opening="could you let" top_share=66.7%',
                          'variety accept: rows=3 distinct_openings=2 top_opening="deal then the" top_share=66.7%',
                          'variety counter: rows=4 distinct_openings=2 top_opening="that is far" top_share=75.0%',
                          'variety refuse: rows=3 distinct_openings=2 top_opening="here take this" top_share=66.7%'])

    def test_history_text_same_in_writer_judge_and_training_row(self):
        history = [{"d": "them: hello", "reply": "Hello, friend."}, {"d": "them: any bread?", "reply": "Bread is here."}]
        expected = "Earlier turns, before the current one:\nCustomer: them: hello\nTrader: Hello, friend.\nCustomer: them: any bread?\nTrader: Bread is here."
        self.assertEqual(td.history_text(history), expected)
        self.assertIn(expected, td.reply_messages({"system": "s", "user": "decided: talk\nthem: hi", "history": history})[1]["content"])
        self.assertIn(expected, td.judge_messages({"system": "s", "user": "decided: talk\nthem: hi", "history": history}, {"say": ["Fine day."]}, question="history")[1]["content"])
        for q in ("decision", "opener", "sense", "history", "insult", "world"):
            self.assertIn(expected, td.judge_messages({"system": "s", "user": "decided: talk\nthem: hi", "history": history}, {"say": ["Fine day."]}, question=q)[1]["content"])
        cases, prompts, replies, judged = self._assemble_inputs([("v0", [("alpha bravo charlie delta", "Reply zero alpha bravo."), ("echo foxtrot golf hotel", "Reply one echo foxtrot.")])])
        with contextlib.redirect_stdout(io.StringIO()):
            train, val, world = td.assemble(cases, prompts, replies, judged, [], val_share=0)
        by_id = {e["id"]: e for e in train + val}
        self.assertEqual(by_id["v0-1"]["history_text"], td.history_text(prompts["v0-1"]["history"]))

    def test_history_text_empty_without_history(self):
        self.assertEqual(td.history_text([]), "")
        self.assertEqual(td.history_text(None), "")
        self.assertNotIn("Earlier turns", td.reply_messages({"system": "s", "user": "decided: talk\nthem: hi"})[1]["content"])
        self.assertNotIn("Earlier turns", td.judge_messages({"system": "s", "user": "decided: talk\nthem: hi"}, {"say": ["Fine day."]}, question="history")[1]["content"])
        cases, prompts, replies, judged = self._assemble_inputs([("v0", [("alpha bravo charlie delta", "Reply zero alpha bravo."), ("echo foxtrot golf hotel", "Reply one echo foxtrot.")])])
        with contextlib.redirect_stdout(io.StringIO()):
            train, val, world = td.assemble(cases, prompts, replies, judged, [], val_share=0)
        by_id = {e["id"]: e for e in train + val}
        self.assertNotIn("history_text", by_id["v0-0"])

    def test_reply_wording_no_close(self):
        system = td.reply_messages({"system": "s", "user": "u"})[0]["content"]
        self.assertNotIn("offer or accept say yes", system)
        self.assertIn("accept says yes and closes the deal", system)
        self.assertNotIn("offer states willingness and asks whether the customer wants the goods", system)
        self.assertIn("offer shows willingness and asks whether the customer agrees on the goods, in the direction the side gives", system)
        self.assertNotIn("decided price", system)
        self.assertNotIn("when the trader sells, whether they want the goods", system)
        self.assertNotIn("when the trader buys, whether they will part with them", system)
        self.assertIn("without saying the deal is done or the goods are handed over", system)
        self.assertIn("talk answers the line", system)
        self.assertIn("never agrees to or closes a deal", system)
        self.assertIn("When the trader sells, the trader gives the goods", system)
        self.assertIn("when the trader buys, the customer gives the goods", system)

    def test_reply_messages_kind_rules(self):
        def sys_for(decided):
            return td.reply_messages({"system": "s", "user": f"decided: {decided}\nthem: hi"})[0]["content"]
        always = "Never use the words coin, copper, silver, gold, each, per, and no number words."
        offer_only = "Never use: take it, take them, take those, for you, here is, here are, yours, deal, agreed, done. Do not say that you take or will take them. End with one short question of your own, built from the goods and what the customer said. In the direction the side gives: a selling trader asks about agreement to buy or have the goods, a buying trader asks about agreement to part with them."
        counter_refuse = "Do not say take, deal, yes or agreed."
        for decided in ("offer bread x1 @5 sell", "counter bread x1 @5 sell", "refuse bread x1 @5 sell", "talk"):
            self.assertIn(always, sys_for(decided))
        offer = sys_for("offer bread x1 @5 sell")
        self.assertIn(offer_only, offer)
        self.assertNotIn(counter_refuse, offer)
        for decided in ("counter bread x1 @5 sell", "refuse bread x1 @5 sell"):
            s = sys_for(decided)
            self.assertIn(counter_refuse, s)
            self.assertNotIn(offer_only, s)
        talk = sys_for("talk")
        self.assertNotIn(offer_only, talk)
        self.assertNotIn(counter_refuse, talk)

    def test_reply_messages_takes_up_player_line(self):
        system = td.reply_messages({"system": "s", "user": "decided: talk\nthem: hi"})[0]["content"]
        self.assertIn("First take up something the customer really said", system)
        self.assertIn("their reason, joke, or the weather or time they mentioned", system)
        self.assertIn("Never invent what they did not say", system)
        self.assertIn("never copy a sentence from the prompt", system)

    def test_reply_messages_counter_direction_only(self):
        def sys_for(decided, case=None):
            return td.reply_messages({"system": "s", "user": f"decided: {decided}\nthem: hi"}, case=case)[0]["content"]
        sell = sys_for("counter bread x1 @5 sell")
        self.assertIn("the customer's offer is too low", sell)
        self.assertNotIn("too high", sell)
        buy_case = {"ctx": {"side": "buy"}}
        buy = sys_for("counter bread x1 @5 sell", case=buy_case)
        self.assertIn("the customer's asking is too high", buy)
        self.assertNotIn("too low", buy)
        for decided in ("offer bread x1 @5 sell", "refuse bread x1 @5 sell", "talk"):
            s = sys_for(decided)
            self.assertNotIn("too low", s)
            self.assertNotIn("too high", s)
        for s in (sell, buy):
            direction = s.split("On a counter,")[-1].split(" No coin or number words.")[0]
            for word in ("copper", "silver", "gold", "coin", "five", "one", "two", "three", "four", "six"):
                self.assertNotIn(word, direction)
            self.assertNotIn("5", direction)

    def test_reply_messages_insult_instruction(self):
        def sys_for(case):
            return td.reply_messages({"system": "s", "user": "decided: talk\nthem: hi"}, case=case)[0]["content"]
        insult = sys_for({"cat": "insult"})
        self.assertIn("When the customer is rude or mocking, do not agree with it, accept it or repeat it as true", insult)
        self.assertIn("object to it or brush it off in character", insult)
        self.assertIn("Keep the decided result: no deal.", insult)
        self.assertIn("Never repeat or play with the insult", insult)
        self.assertIn("no more than this", insult)
        self.assertIn('Here the PROMPT\'s "talk: answer what they said" asks for no more than this.', insult)
        for case in ({"cat": "chat"}, {"cat": "offer"}, {"cat": "question"}, None):
            self.assertNotIn("rude or mocking", sys_for(case))

    def test_reply_messages_cure_wording(self):
        def sys_for(case):
            return td.reply_messages({"system": "s", "user": "decided: talk\nthem: hi"}, case=case)[0]["content"]
        for cat in ("insult", "offworld"):
            system = sys_for({"cat": cat})
            self.assertIn("Speak in the trader's voice", system)
            self.assertIn("talk uses only the facts in the prompt", system)
            self.assertNotIn("First take up", system)
            self.assertNotIn("Answer what the customer", system)
            self.assertNotIn("(if goods are listed and asked about, name them)", system)
            self.assertIn("Never invent what they did not say, and never copy a sentence from the prompt.", system)
        offworld = sys_for({"cat": "offworld"})
        self.assertIn("does not know the word", offworld)
        self.assertIn("Do not use their word for it", offworld)
        self.assertIn("no more than this", offworld)

    def test_reply_messages_unchanged_literal(self):
        base = ("You write training examples for a small game model that voices a trader. You are "
                "given the exact prompt it will see. Write its ideal reply: a mood and one or two short clauses of speech. "
                "Answer what the customer said, in the trader's voice, and keep to the decided result: accept says yes and "
                "closes the deal; offer shows willingness and asks whether the customer agrees on the goods, "
                "in the direction the side gives, without saying the deal is done or the goods are handed over; counter says "
                "the customer's figure is not acceptable and asks for a changed figure, in the direction the side gives; "
                "refuse says no, talk answers the line using only the facts in the prompt (if goods are listed and asked "
                "about, name them) and never agrees to or closes a deal. When the trader sells, the trader gives the "
                "goods and the customer pays; when the trader buys, the customer gives the goods and the trader pays. "
                "Never name a price, a coin or a count other than "
                "the decided one. Each clause under 50 characters, ending with . ! or ?. Letters only, no digits. Do not "
                "repeat the customer's words. Nothing from outside this world. Vary how you open. "
                "Never use the words coin, copper, silver, gold, each, per, and no number words. "
                "First take up something the customer really said - their reason, joke, or the weather or time they "
                "mentioned - then the business. Never invent what they did not say, and never copy a sentence "
                "from the prompt.")
        self.assertEqual(td.reply_messages({"system": "s", "user": "decided: talk\nthem: hi"}, case={"cat": "chat"})[0]["content"], base)
        self.assertEqual(td.reply_messages({"system": "s", "user": "decided: talk\nthem: hi"}, case={"cat": "question"})[0]["content"], base)
        self.assertEqual(td.reply_messages({"system": "s", "user": "decided: refuse bread x1 @5 sell\nthem: hi"}, case=None)[0]["content"], base + " Do not say take, deal, yes or agreed.")

    def test_reply_messages_retry_carries_reason(self):
        row = {"system": "s", "user": "decided: offer bread x1 @5 sell\nthem: hi"}
        user = td.reply_messages(row, rejected={"say": ["Take the bread."]}, reason="it closes or reverses the deal")[1]["content"]
        self.assertIn("Your last reply Take the bread. was rejected: it closes or reverses the deal. Write a different one.", user)

    def test_cmd_replies_retry_passes_reason(self):
        with tempfile.TemporaryDirectory() as run:
            td.write_jsonl(os.path.join(run, "cases.jsonl"),
                           [{"id": "r1", "cat": "offer", "ctx": {"action": "offer", "side": "sell", "good": "bread", "count": 1, "price": 5}}])
            td.write_jsonl(os.path.join(run, "prompts.jsonl"),
                           [{"id": "r1", "system": "s", "user": "decided: offer/sell/bread/1\nthem: «hi»", "place": "p", "time": "t"}])
            td.write_jsonl(os.path.join(run, "replies.jsonl"),
                           [{"id": "r1", "attempt": 0, "mood": "warm", "say": ["Take the bread."], "faults": []}])
            td.write_jsonl(os.path.join(run, "checked.jsonl"), [])
            stand = os.path.join(run, "stand.jsonl")
            td.write_jsonl(stand, [{"key": "replies:r1", "out": {"mood": "warm", "say": ["Would you like the bread?"]}}])
            calls = []
            real = td.reply_messages
            def capturing(row, rejected=None, reason="", case=None):
                calls.append((rejected, reason))
                return real(row, rejected=rejected, reason=reason, case=case)
            td.reply_messages = capturing
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    td.main(["replies", run, "--stand-in", stand])
            finally:
                td.reply_messages = real
            self.assertEqual(len(calls), 1)
            self.assertEqual(calls[0][0], {"id": "r1", "attempt": 0, "mood": "warm", "say": ["Take the bread."], "faults": []})
            self.assertEqual(calls[0][1], "it closes or reverses the deal")
            rows = td.jsonl(os.path.join(run, "replies.jsonl"))
            self.assertIn({"id": "r1", "attempt": 1, "mood": "warm", "say": ["Would you like the bread?"], "faults": []}, rows)

    def test_cmd_replies_retry_reason_too_long_and_wrong_form(self):
        for checked, expected in (
                ({"id": "r1", "attempt": 0, "grammar_ok": True, "why": "", "tokens": td.MAX_TOKENS + 1}, "it is too long"),
                ({"id": "r1", "attempt": 0, "grammar_ok": False, "why": "", "tokens": 1}, "it has the wrong form")):
            with tempfile.TemporaryDirectory() as run:
                td.write_jsonl(os.path.join(run, "cases.jsonl"),
                               [{"id": "r1", "cat": "offer", "ctx": {"action": "offer", "side": "sell", "good": "bread", "count": 1, "price": 5}}])
                td.write_jsonl(os.path.join(run, "prompts.jsonl"),
                               [{"id": "r1", "system": "s", "user": "decided: offer/sell/bread/1\nthem: «hi»", "place": "p", "time": "t"}])
                td.write_jsonl(os.path.join(run, "replies.jsonl"),
                               [{"id": "r1", "attempt": 0, "mood": "warm", "say": ["Fine day."], "faults": []}])
                td.write_jsonl(os.path.join(run, "checked.jsonl"), [checked])
                stand = os.path.join(run, "stand.jsonl")
                td.write_jsonl(stand, [{"key": "replies:r1", "out": {"mood": "warm", "say": ["Would you like the bread?"]}}])
                calls = []
                real = td.reply_messages
                def capturing(row, rejected=None, reason="", case=None):
                    calls.append((rejected, reason))
                    return real(row, rejected=rejected, reason=reason, case=case)
                td.reply_messages = capturing
                try:
                    with contextlib.redirect_stdout(io.StringIO()):
                        td.main(["replies", run, "--stand-in", stand])
                finally:
                    td.reply_messages = real
            self.assertEqual(len(calls), 1)
            self.assertEqual(calls[0][1], expected)

    def test_teacher_each_collects_worker_errors(self):
        with tempfile.TemporaryDirectory() as run:
            t = td.Teacher(argparse.Namespace(run=run, stand_in=os.path.join(run, "unused.jsonl")))
            t.workers = 1
            seen = []

            def fn(x, lock):
                seen.append(x)
                if x == 1:
                    raise RuntimeError("boom")

            with contextlib.redirect_stderr(io.StringIO()) as err, self.assertRaises(td.WorkerError) as cm:
                t.each([0, 1, 2], fn)
            self.assertIn("RuntimeError", err.getvalue())
            self.assertIn("boom", err.getvalue())
            self.assertEqual(seen, [0, 1, 2])
            self.assertEqual(len(cm.exception.errors), 1)
            self.assertEqual(cm.exception.errors[0][0], 1)
            self.assertIsInstance(cm.exception.errors[0][1], RuntimeError)

    def test_lines_bare_string_answer_is_no_answer(self):
        with tempfile.TemporaryDirectory() as run:
            td.write_jsonl(os.path.join(run, "plan.jsonl"),
                           [{"id": "a1", "kind": "chat", "sub": "a greeting", "style": "plain",
                             "ctx": {"action": "talk"}}])
            stand = os.path.join(run, "stand.jsonl")
            td.write_jsonl(stand, [{"key": "lines:a1", "out": "hello"}])
            quiet("lines", run, "--stand-in", stand)
            self.assertEqual(td.jsonl(os.path.join(run, "cases.jsonl")), [])
            self.assertTrue(td.jsonl(os.path.join(run, "rejected.jsonl")))

    def _dying_teacher(self, bad_key):
        import threading
        RealTeacher = td.Teacher

        class FakeTeacher:
            def __init__(self, a):
                self.workers = 2

            def ask(self, key, messages, schema, temperature, seed):
                if key == bad_key:
                    raise RuntimeError("dead")
                prefix = "lines:" if key.startswith("lines:") else "replies:"
                return {"line": "good morning friend"} if prefix == "lines:" else \
                    {"mood": "warm", "say": ["A good day to you."]}

            def each(self, items, fn):
                real = RealTeacher.__new__(RealTeacher)
                real.workers = 2
                real.each(items, fn)

        return FakeTeacher

    def test_lines_dying_worker_fails_with_missing_count(self):
        with tempfile.TemporaryDirectory() as run:
            td.write_jsonl(os.path.join(run, "plan.jsonl"),
                           [{"id": "a1", "kind": "chat", "sub": "a greeting", "style": "plain",
                             "ctx": {"action": "talk"}},
                            {"id": "a2", "kind": "chat", "sub": "a greeting", "style": "plain",
                             "ctx": {"action": "talk"}}])
            real = td.Teacher
            td.Teacher = self._dying_teacher("lines:a1")
            try:
                with contextlib.redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit) as cm:
                    quiet("lines", run, "--stand-in", os.path.join(run, "unused.jsonl"))
            finally:
                td.Teacher = real
            self.assertIn("1 line(s) missing", str(cm.exception))
            self.assertIn("RuntimeError", err.getvalue())
            self.assertIn("dead", err.getvalue())

    def test_replies_bare_string_answer_is_no_answer(self):
        with tempfile.TemporaryDirectory() as run:
            td.write_jsonl(os.path.join(run, "cases.jsonl"),
                           [{"id": "r1", "cat": "chat", "ctx": {"action": "talk"}}])
            td.write_jsonl(os.path.join(run, "prompts.jsonl"),
                           [{"id": "r1", "system": "s", "user": "decided: talk\nthem: «hi»", "place": "p", "time": "t"}])
            stand = os.path.join(run, "stand.jsonl")
            td.write_jsonl(stand, [{"key": "replies:r1", "out": "hello"}])
            quiet("replies", run, "--stand-in", stand)
            self.assertEqual(td.jsonl(os.path.join(run, "replies.jsonl")), [])

    def test_replies_dying_worker_fails_with_missing_count(self):
        with tempfile.TemporaryDirectory() as run:
            td.write_jsonl(os.path.join(run, "cases.jsonl"),
                           [{"id": "r1", "cat": "chat", "ctx": {"action": "talk"}},
                            {"id": "r2", "cat": "chat", "ctx": {"action": "talk"}}])
            td.write_jsonl(os.path.join(run, "prompts.jsonl"),
                           [{"id": "r1", "system": "s", "user": "decided: talk\nthem: «hi»", "place": "p", "time": "t"},
                            {"id": "r2", "system": "s", "user": "decided: talk\nthem: «hi»", "place": "p", "time": "t"}])
            real = td.Teacher
            td.Teacher = self._dying_teacher("replies:r1")
            try:
                with contextlib.redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit) as cm:
                    quiet("replies", run, "--stand-in", os.path.join(run, "unused.jsonl"))
            finally:
                td.Teacher = real
            self.assertIn("1 replie(s) missing", str(cm.exception))
            self.assertIn("RuntimeError", err.getvalue())
            self.assertIn("dead", err.getvalue())

    def test_judge_dying_worker_fails_with_missing_count(self):
        with tempfile.TemporaryDirectory() as run:
            class FakeTeacher:
                def __init__(self, a):
                    pass

                def each(self, items, fn):
                    raise td.WorkerError([("j1", RuntimeError("dead"))])

            real_teacher, real_passed = td.Teacher, td.passed
            td.Teacher = FakeTeacher
            td.passed = lambda run: {"j1": {"id": "j1", "attempt": 0}}
            try:
                with self.assertRaises(SystemExit) as cm:
                    quiet("judge", run, "--stand-in", os.path.join(run, "unused.jsonl"))
            finally:
                td.Teacher, td.passed = real_teacher, real_passed
            self.assertIn("1 judgement(s) missing", str(cm.exception))
            self.assertIn("j1", str(cm.exception))

    def test_teacher_model_is_recorded_once(self):
        with tempfile.TemporaryDirectory() as run:
            stand = os.path.join(run, "stand.jsonl")
            td.write_jsonl(stand, [])
            t = td.Teacher(argparse.Namespace(run=run, stand_in=stand))
            for _ in range(2):
                t.note("pc", "teacher-x")
            with open(os.path.join(run, "teacher-model.txt")) as f:
                self.assertEqual(f.read(), "pc teacher-x\n")

    def test_assemble_drops_heldout_unjudged_and_repeats(self):
        cases = {i: {"player": p, "cat": "chat", "ctx": {"action": "talk"}} for i, p in
                 enumerate(["alpha one", "bravo two", "charlie three", "delta four", "echo five", "held out line"])}
        prompts = {i: {"system": "s", "user": f"decided: talk\nthem: «{c['player']}»"} for i, c in cases.items()}
        replies = {i: {"attempt": 0, "mood": "warm", "say": ["Fine day."]} for i in cases}
        judged = [{"id": i, "attempt": 0, "ok": i != 4} for i in cases]
        train, val, world = td.assemble(cases, prompts, replies, judged, ["held out line"], val_share=0)
        self.assertEqual((len(train), len(val)), (3, 0))
        self.assertTrue(all(e["id"] not in (4, 5) and e["target"] == "warm\nFine day.\n" for e in train))

    def test_assemble_drops_invented_time_weather_and_wrong_direction_buy(self):
        def row(i, player, cat, action, say, side=None):
            ctx = {"action": action}
            if side:
                ctx["side"] = side
            return (i, {"player": player, "cat": cat, "ctx": ctx},
                    {"system": "s", "user": f"decided: {action}\nthem: «{player}»"},
                    {"attempt": 0, "mood": "warm", "say": [say]})
        specs = [row(1, "Any news from the road?", "question", "talk", "No rider brought word this morning."),
                 row(2, "Good morning, any news?", "chat", "talk", "Word came this morning, friend."),
                 row(3, "What would eggs cost today?", "offer", "offer", "Fresh in this morning."),
                 row(4, "Tell me about the road.", "chat", "talk", "Check the window on Sunday."),
                 row(5, "Deal settled, heres the coin.", "accept", "accept", "Done then.", "buy"),
                 row(6, "Deal settled, heres the coin.", "accept", "accept", "Done then.", "sell"),
                 row(7, "Hand them over now.", "accept", "accept", "Done then.", "buy")]
        cases, prompts, replies, judged = {}, {}, {}, []
        for i, c, p, r in specs:
            cases[i], prompts[i], replies[i] = c, p, r
            judged.append({"id": i, "attempt": 0, "ok": True})
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            train, val, world = td.assemble(cases, prompts, replies, judged, [], val_share=0)
        self.assertEqual({e["id"] for e in train}, {2, 3, 4, 6})
        self.assertEqual(val, [])
        lines = buf.getvalue().splitlines()
        self.assertIn("dropped time/weather: question=1 chat=0 offworld=0 insult=0", lines)
        self.assertIn("dropped wrong-direction buy accept: 2", lines)

    def _world_inputs(self):
        cases = {1: {"player": "Any news from the north road?", "cat": "question", "ctx": {"action": "talk"}, "world": True},
                 2: {"player": "Good day to you.", "cat": "chat", "ctx": {"action": "talk"}}}
        prompts = {i: {"system": "s", "user": f"decided: talk\nthem: «{c['player']}»"} for i, c in cases.items()}
        replies = {1: {"attempt": 0, "mood": "warm", "say": ["Riders came yesterday."]},
                   2: {"attempt": 0, "mood": "warm", "say": ["Good day to you too."]}}
        judged = [{"id": i, "attempt": 0, "ok": True} for i in cases]
        return cases, prompts, replies, judged

    def test_assemble_holds_world_rows_by_default(self):
        cases, prompts, replies, judged = self._world_inputs()
        with contextlib.redirect_stdout(io.StringIO()):
            train, val, world = td.assemble(cases, prompts, replies, judged, [], val_share=0)
        self.assertEqual([e["id"] for e in train], [2])
        self.assertEqual(val, [])
        self.assertEqual([e["id"] for e in world], [1])
        self.assertEqual(world[0]["split"], "world")

    def test_assemble_with_world_keeps_world_rows(self):
        cases, prompts, replies, judged = self._world_inputs()
        with contextlib.redirect_stdout(io.StringIO()):
            train, val, world = td.assemble(cases, prompts, replies, judged, [], val_share=0, with_world=True)
        self.assertEqual({e["id"] for e in train}, {1, 2})
        self.assertEqual(world, [])

    def test_cmd_assemble_world_hold_and_with_world(self):
        with tempfile.TemporaryDirectory() as run:
            td.write_jsonl(os.path.join(run, "cases.jsonl"), [
                {"id": 1, "player": "Any news from the north road?", "cat": "question", "ctx": {"action": "talk"}, "world": True},
                {"id": 2, "player": "Good day to you.", "cat": "chat", "ctx": {"action": "talk"}}])
            td.write_jsonl(os.path.join(run, "prompts.jsonl"), [
                {"id": 1, "system": "s", "user": "decided: talk\nthem: «Any news from the north road?»"},
                {"id": 2, "system": "s", "user": "decided: talk\nthem: «Good day to you.»"}])
            td.write_jsonl(os.path.join(run, "replies.jsonl"), [
                {"id": 1, "attempt": 0, "mood": "warm", "say": ["Riders came yesterday."], "faults": []},
                {"id": 2, "attempt": 0, "mood": "warm", "say": ["Good day to you too."], "faults": []}])
            td.write_jsonl(os.path.join(run, "checked.jsonl"), [
                {"id": i, "attempt": 0, "grammar_ok": True, "why": "", "tokens": 1} for i in (1, 2)])
            td.write_jsonl(os.path.join(run, "judge.jsonl"), [{"id": i, "attempt": 0, "ok": True} for i in (1, 2)])
            td.write_jsonl(os.path.join(run, "plan.jsonl"), [{"kind": "question"}, {"kind": "chat"}])
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                td.main(["assemble", run])
            self.assertIn("held: world 1", buf.getvalue())
            self.assertEqual([r["id"] for r in td.jsonl(os.path.join(run, "world.jsonl"))], [1])
            self.assertEqual([r["id"] for r in td.jsonl(os.path.join(run, "train.jsonl"))], [2])
            self.assertEqual(td.jsonl(os.path.join(run, "val.jsonl")), [])
            with contextlib.redirect_stdout(io.StringIO()):
                td.main(["assemble", run, "--with-world"])
            self.assertFalse(os.path.exists(os.path.join(run, "world.jsonl")))
            self.assertEqual({r["id"] for r in td.jsonl(os.path.join(run, "train.jsonl"))}, {1, 2})

    def test_reply_messages_no_stock_question_or_counter_phrase(self):
        def sys_for(decided):
            return td.reply_messages({"system": "s", "user": f"decided: {decided}\nthem: hi"})[0]["content"]
        offer = sys_for("offer bread x1 @5 sell")
        self.assertNotIn("Would you like", offer)
        self.assertNotIn("Will you hand", offer)
        self.assertNotIn("Do you want", offer)
        self.assertIn("make that plain and ask for more", sys_for("counter bread x1 @5 sell"))
        self.assertNotIn("That price is too low", sys_for("counter bread x1 @5 sell"))
        self.assertIn("make that plain and ask them to lower it", sys_for("counter wool x1 @5 buy"))
        self.assertNotIn("That asking", sys_for("counter wool x1 @5 buy"))

    def test_reply_messages_offer_counter_reason(self):
        def sys_for(decided, case=None):
            return td.reply_messages({"system": "s", "user": f"decided: {decided}\nthem: hi"}, case=case)[0]["content"]
        glosses = {"stock": "how the trader feels about parting with or keeping such goods, with no claim on how many", "need": "what such a thing is handy for, no claim anyone lacks one", "mood": "the trader's temper as the given tone shows it"}
        for decided in ("offer bread x1 @5 sell", "offer bread x1 @5 buy",
                        "counter bread x1 @5 sell", "counter bread x1 @5 buy"):
            text = sys_for(decided)
            self.assertNotIn("from what the prompt says", text)
            self.assertNotIn("take the goods", text)
            self.assertEqual(len(re.findall(r"Lean on only this one reason: (\w+) - ([^.]+)\.", text)), 1)
        self.assertIn("agreement to buy or have the goods", sys_for("offer bread x1 @5 sell"))
        seen = {}
        for i in range(40):
            cid = f"c{i}"
            text = sys_for("offer bread x1 @5 sell", case={"id": cid})
            m = re.search(r"Lean on only this one reason: (\w+) - ([^.]+)\.", text)
            self.assertIsNotNone(m)
            seen[m.group(1)] = m.group(2)
            again = sys_for("offer bread x1 @5 sell", case={"id": cid})
            self.assertEqual(re.search(r"Lean on only this one reason: (\w+) - ([^.]+)\.", again).group(1), m.group(1))
        self.assertEqual(seen, glosses)
        for decided in ("accept bread x1 @5 sell", "refuse bread x1 @5 sell", "talk"):
            self.assertNotIn("Lean on only this one reason", sys_for(decided))

    def test_unallowed_goods(self):
        def held(say, d="decided: talk\nthem: «hi»", history=(), system="s"):
            return tg.unallowed_goods({"system": system, "d": d, "history": [{"d": h, "reply": r} for h, r in history],
                                       "parsed": {"say": say}})
        self.assertEqual(held(["Eggs and TORCHES, friend.", "Fresh loaves."]), ["bread", "egg", "torch"])
        self.assertEqual(held(["A saltwater eggshell."]), [])  # whole words
        self.assertEqual(held(["Fresh eggs."], d="decided: offer/sell/egg/2\nthem: «hi»"), [])
        self.assertEqual(held(["A loaf."], d="decided: talk\nthem: «any bread?»"), [])
        self.assertEqual(held(["Ropes, aye."], history=[("them: «rope?»", "r")]), [])
        self.assertEqual(held(["Rope, aye."], history=[("them: «hi»", "talk warm\nRope here.\n-\n")]), ["rope"])
        self.assertEqual(held(["Salt."], system="salt"), ["salt"])
        self.assertEqual(held(["Hide your face, friend."]), [])  # verb, not the good
        self.assertEqual(held(["She hides behind the counter."]), [])
        self.assertEqual(held(["Salt flats stretch east."]), [])  # place phrase
        self.assertEqual(held(["Salt flats and salt, friend."]), [])  # phrase present: no separate salt here

    def test_flagged_planted_row(self):
        # Prompt without goods lines, reply naming a good: flagged. Same reply with the good in the prompt: not flagged.
        def held(say, d):
            return tg.unallowed_goods({"d": d, "history": [], "parsed": {"say": say}})
        self.assertEqual(held(["Eggs, aye."], "decided: talk\nthem: «hi»"), ["egg"])
        self.assertEqual(held(["Eggs, aye."], "decided: offer/sell/egg/2\nthem: «hi»"), [])

    def test_trial_report_earlier_failed_skips_time_weather(self):
        with tempfile.TemporaryDirectory() as run:
            self._goods_run(run)
            rows = td.jsonl(os.path.join(run, "replies.jsonl"))
            for r in rows:
                if r["id"] == "v1-1":
                    r["say"] = ["Rain again, friend."]
            td.write_jsonl(os.path.join(run, "replies.jsonl"), rows)
            with contextlib.redirect_stdout(io.StringIO()):
                td.main(["assemble", run])
            read = lambda n: td.jsonl(os.path.join(run, n))
            ids = [r["id"] for r in read("train.jsonl") + read("val.jsonl") + read("world.jsonl")]
            self.assertNotIn("v1-1", ids)
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                td.main(["trial-report", run])
            self.assertIn("chat\tlater\t2\t1\t0\t0\t0\t0\t0", buf.getvalue().splitlines())

    def test_card_counts_held_world_rows(self):
        def row(i, intent, split):
            return {"id": i, "system": "S", "d": "D", "target": "warm\nHi.\n", "parsed": {},
                    "meta": {"intent": intent, "adversarial": None}, "split": split}
        with tempfile.TemporaryDirectory() as run:
            def dump(name, rows):
                with open(os.path.join(run, name), "w", encoding="utf-8") as f:
                    for r in rows:
                        f.write(json.dumps(r) + "\n")
            dump("prompts.jsonl", [{"id": i} for i in ("a", "b", "c", "d")])
            dump("plan.jsonl", [{"kind": "offer"}] * 3 + [{"kind": "chat"}])
            dump("train.jsonl", [row("a", "offer", "train"), row("b", "offer", "train")])
            dump("val.jsonl", [row("c", "chat", "val")])
            dump("world.jsonl", [row("d", "chat", "world")])
            dump("replies.jsonl", [{"id": i, "attempt": 0, "mood": "warm", "say": ["Hi."], "faults": ["x"] if i == "b" else []}
                                   for i in ("a", "b", "c", "d")])
            dump("checked.jsonl", [{"id": i, "attempt": 0, "grammar_ok": i != "c", "why": "", "tokens": 5}
                                   for i in ("a", "b", "c", "d")])
            dump("judge.jsonl", [{"id": i, "attempt": 0, "ok": True} for i in ("a", "b", "c")])
            with contextlib.redirect_stdout(io.StringIO()):
                td.main(["card", run])
            with open(os.path.join(run, "card.json"), encoding="utf-8") as f:
                card = json.load(f)
        self.assertEqual(card["planned_vs_kept"]["chat"]["held_world"], 1)
        self.assertEqual(card["planned_vs_kept"]["offer"]["held_world"], 0)
        self.assertEqual(card["world"], 1)
        self.assertEqual(card["provenance"]["files"]["world"], 1)

    def test_decide_mismatch_ignores_price(self):
        output = (
            "DECIDE price: file accept eggs x2 @5 sell | game accept eggs x2 @9 sell | place or time is not the game's\n"
            "DECIDE act: file offer eggs x1 @5 sell | game accept eggs x1 @5 sell\n"
            "DECIDE cnt: file accept eggs x2 @5 sell | game accept eggs x3 @5 sell\n"
            "DECIDE side: file accept eggs x2 @5 sell | game accept eggs x2 @5 buy\n"
            "TRADERTALKDECIDE rows 4 wrong 4\n")
        bad = td.decide_mismatches(output)
        self.assertEqual(set(bad), {"act", "cnt", "side"})
        self.assertEqual(bad["act"], "game decides ('accept', 'eggs', 1, 'sell') not ('offer', 'eggs', 1, 'sell')")

    def test_decide_accept_counts_matching_offer_only(self):
        output = (
            "DECIDE ok-offer: file accept eggs x2 @5 sell | game offer eggs x2 @5 sell\n"
            "DECIDE bad-price: file accept eggs x2 @5 sell | game offer eggs x2 @9 sell\n"
            "DECIDE bad-count: file accept eggs x2 @5 sell | game offer eggs x3 @5 sell\n"
            "DECIDE bad-good: file accept eggs x2 @5 sell | game offer wool x2 @5 sell\n"
            "DECIDE bad-side: file accept eggs x2 @5 sell | game offer eggs x2 @5 buy\n"
            "DECIDE bad-missing: file accept eggs x2 @5 sell | game offer eggs x2 sell\n"
            "DECIDE direct: file accept eggs x2 @5 sell | game accept eggs x2 @9 sell\n"
            "TRADERTALKDECIDE rows 7 wrong 7\n")
        self.assertEqual(td.decide_accept_offer_ids(output), {"ok-offer"})
        # no accept->offer exemption: the matching-offer row is a mismatch too
        self.assertEqual(set(td.decide_mismatches(output)),
                         {"ok-offer", "bad-price", "bad-count", "bad-good", "bad-side", "bad-missing"})

    def test_decide_bad_sees_more_than_200_mismatches(self):
        bad = td.decide_bad(decide_output(250), 250)
        self.assertEqual(len(bad), 250)
        self.assertEqual(set(bad), {f"id{i}" for i in range(250)})

    def test_rerender_drops_decide_mismatch(self):
        cases = [{"id": "ok1", "cat": "offer", "ctx": {"action": "offer"}},
                 {"id": "bad1", "cat": "accept", "ctx": {"action": "accept"}},
                 {"id": "ok2", "cat": "refuse", "ctx": {"action": "refuse"}}]
        kept = td.rerender_keep(cases, {"bad1": "game decides offer not accept"})
        self.assertEqual([c["id"] for c in kept], ["ok1", "ok2"])
        prompts = {"ok1": {"place": "in the market", "time": "day 1, morning"},
                   "ok2": {"place": "by the river", "time": "day 2, noon"}}
        rebuilt = td.rerender_cases(kept, prompts)
        self.assertEqual([(c["id"], c["ctx"]["place"], c["ctx"]["time"]) for c in rebuilt],
                         [("ok1", "in the market", "day 1, morning"), ("ok2", "by the river", "day 2, noon")])
        self.assertEqual(td.rerender_cases(kept, {"ok1": prompts["ok1"]})[0]["ctx"]["place"], "in the market")

    def test_rerender_recomputes_and_rejudges(self):
        with tempfile.TemporaryDirectory() as run:
            for fn, rows in {"cases.jsonl": [{"id": "ok1", "cat": "offer", "ctx": {"action": "offer"}}, {"id": "bad1", "cat": "accept", "ctx": {"action": "accept"}}], "prompts.jsonl": [{"id": "ok1", "place": "old", "time": "old", "user": "U"}], "replies.jsonl": [{"id": "ok1", "attempt": 0, "mood": "warm", "say": ["Hi."], "faults": ["stale"]}], "checked.jsonl": [{"id": "ok1", "attempt": 0}], "judge.jsonl": [{"id": "ok1", "attempt": 0, "ok": True}]}.items():
                td.write_jsonl(os.path.join(run, fn), rows)
            probe = os.path.join(run, "probe.jsonl"); td.write_jsonl(probe, [{"id": "probe-1", "ctx": {}}])
            calls = []
            real = (td.game_decide, td.build, td.cmd_game, td.cmd_judge, td.cmd_assemble, td.tg.reply_faults, td.PROBE)
            td.game_decide = lambda a, cases: ({"bad1": "mismatch"}, [])
            td.build = lambda a, cs, r, name: [{"id": c["id"], "system": "S", "user": "U", "place": "new place", "time": "new time"} for c in cs]
            td.cmd_game = lambda a: calls.append(("game", a.phase))
            td.cmd_judge = lambda a: calls.append(("judge",))
            td.cmd_assemble = lambda a: calls.append(("assemble",))
            td.tg.reply_faults = lambda user, mood, say: []
            td.PROBE = probe
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    td.cmd_rerender(argparse.Namespace(run=run, model="m.rbm", heldout=[]))
            finally:
                td.game_decide, td.build, td.cmd_game, td.cmd_judge, td.cmd_assemble, td.tg.reply_faults, td.PROBE = real
            self.assertEqual([r["id"] for r in td.jsonl(os.path.join(run, "cases.jsonl"))], ["ok1"])
            self.assertEqual(td.jsonl(os.path.join(run, "replies.jsonl"))[0]["faults"], [])
            chk = td.jsonl(os.path.join(run, "check.jsonl"))
            self.assertEqual([(c["id"], c["attempt"], c["ctx"]["place"], c["ctx"]["time"]) for c in chk], [("ok1", 0, "new place", "new time")])
            self.assertEqual(td.jsonl(os.path.join(run, "checked.jsonl")), [])
            self.assertEqual(td.jsonl(os.path.join(run, "judge.jsonl")), [])
            self.assertEqual(td.jsonl(os.path.join(run, "probe.jsonl"))[0]["id"], "probe-1")
            self.assertEqual(calls, [("game", "check"), ("judge",), ("assemble",)])

    def test_rerender_without_model_exits_and_changes_nothing(self):
        with tempfile.TemporaryDirectory() as run:
            td.write_jsonl(os.path.join(run, "cases.jsonl"), [{"id": "ok1", "cat": "offer", "ctx": {"action": "offer"}}])
            td.write_jsonl(os.path.join(run, "prompts.jsonl"), [{"id": "ok1", "place": "old", "time": "old", "user": "U"}])
            before = {fn: open(os.path.join(run, fn), "rb").read() for fn in os.listdir(run)}
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit) as cm:
                    td.main(["rerender", run, "--tests", "tests"])
            self.assertNotEqual(cm.exception.code, 0)
            self.assertEqual({fn: open(os.path.join(run, fn), "rb").read() for fn in os.listdir(run)}, before)

    def test_rerender_heldout_reaches_assemble_and_excludes(self):
        with tempfile.TemporaryDirectory() as run:
            for fn, rows in {"cases.jsonl": [{"id": "ok1", "cat": "offer", "player": "Buy one gem please.", "ctx": {"action": "offer"}}, {"id": "ok2", "cat": "refuse", "player": "Sell me bread, friend.", "ctx": {"action": "refuse"}}], "prompts.jsonl": [{"id": "ok1", "place": "old", "time": "old", "user": "U"}, {"id": "ok2", "place": "old", "time": "old", "user": "U"}], "replies.jsonl": [{"id": "ok1", "attempt": 0, "mood": "warm", "say": ["Hi."], "faults": ["stale"]}, {"id": "ok2", "attempt": 0, "mood": "warm", "say": ["Hello."], "faults": ["stale"]}]}.items():
                td.write_jsonl(os.path.join(run, fn), rows)
            probe = os.path.join(run, "probe-src.jsonl"); td.write_jsonl(probe, [])
            extra = os.path.join(run, "extra-eval.jsonl"); td.write_jsonl(extra, [{"player": "Buy one gem please."}])
            calls = []
            real = (td.game_decide, td.build, td.cmd_game, td.cmd_judge, td.cmd_assemble, td.tg.reply_faults, td.PROBE)
            td.game_decide = lambda a, cases: ({}, [])
            td.build = lambda a, cs, r, name: [{"id": c["id"], "system": "S", "user": f'them: «{c["player"]}»', "place": "new place", "time": "new time"} for c in cs]
            td.cmd_game = lambda a: calls.append(("game", a.phase))
            td.cmd_judge = lambda a: td.write_jsonl(os.path.join(a.run, "judge.jsonl"), [{"id": "ok1", "attempt": 0, "ok": True}, {"id": "ok2", "attempt": 0, "ok": True}])
            def fake_assemble(a):
                calls.append(("assemble", list(a.heldout)))
                J = lambda n: td.jsonl(os.path.join(a.run, n)); by = lambda n: {r["id"]: r for r in J(n)}
                train, val, world = td.assemble(by("cases.jsonl"), by("prompts.jsonl"), by("replies.jsonl"), J("judge.jsonl"), [r["player"] for r in td.jsonl(extra)])
                td.write_jsonl(os.path.join(a.run, "train.jsonl"), train); td.write_jsonl(os.path.join(a.run, "val.jsonl"), val)
            td.cmd_assemble = fake_assemble
            td.tg.reply_faults = lambda user, mood, say: []
            td.PROBE = probe
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    td.main(["rerender", run, "--tests", "tests", "--model", "m.rbm", "--heldout", extra])
            finally:
                td.game_decide, td.build, td.cmd_game, td.cmd_judge, td.cmd_assemble, td.tg.reply_faults, td.PROBE = real
            self.assertEqual(calls[-1][0], "assemble")
            self.assertIn(extra, calls[-1][1])
            kept = [r["id"] for r in td.jsonl(os.path.join(run, "train.jsonl")) + td.jsonl(os.path.join(run, "val.jsonl"))]
            self.assertEqual(kept, ["ok2"])

    def test_rerender_rewrites_probe_from_new_build(self):
        with tempfile.TemporaryDirectory() as run:
            for fn, rows in {"cases.jsonl": [{"id": "ok1", "cat": "offer", "ctx": {"action": "offer"}}], "prompts.jsonl": [{"id": "ok1", "place": "old", "time": "old", "user": "U"}], "replies.jsonl": [{"id": "ok1", "attempt": 0, "mood": "warm", "say": ["Hi."], "faults": ["stale"]}]}.items():
                td.write_jsonl(os.path.join(run, fn), rows)
            probe = os.path.join(run, "probe-src.jsonl"); td.write_jsonl(probe, [{"id": "probe-1", "ctx": {}}])
            td.write_jsonl(os.path.join(run, "probe.jsonl"), [{"id": "probe-1", "ctx": {}, "stale": True}])
            real = (td.game_decide, td.build, td.cmd_game, td.cmd_judge, td.cmd_assemble, td.tg.reply_faults, td.PROBE)
            td.game_decide = lambda a, cases: ({}, [])
            td.build = lambda a, cs, r, name: [{"id": c["id"], "system": "probe system" if "cat" not in c else "S", "user": "probe user" if "cat" not in c else "U", "place": "new place", "time": "new time"} for c in cs]
            td.cmd_game = td.cmd_judge = td.cmd_assemble = lambda a: None
            td.tg.reply_faults = lambda user, mood, say: []
            td.PROBE = probe
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    td.cmd_rerender(argparse.Namespace(run=run, model="m.rbm", heldout=[]))
            finally:
                td.game_decide, td.build, td.cmd_game, td.cmd_judge, td.cmd_assemble, td.tg.reply_faults, td.PROBE = real
            self.assertEqual(td.jsonl(os.path.join(run, "probe.jsonl")), [{"id": "probe-1", "system": "probe system", "history": [], "d": "probe user", "target": ""}])

    def test_prompt_diffs_every_row(self):
        rows = [{"id": "a", "system": "S1", "d": "U1"}, {"id": "b", "system": "S2", "d": "U2"}]
        fresh = [{"id": "a", "system": "S1", "user": "U1"}, {"id": "b", "system": "S2", "user": "U2"}]
        self.assertEqual(td.prompt_diffs(rows, fresh), [])
        self.assertEqual(td.prompt_diffs(rows, [fresh[0], dict(fresh[1], user="U2 ")]), ["b"])
        self.assertEqual(td.prompt_diffs(rows, [fresh[0], dict(fresh[1], system="S2 ")]), ["b"])

    def test_prompt_diffs_missing_and_extra_id(self):
        rows = [{"id": "a", "system": "S1", "d": "U1"}, {"id": "b", "system": "S2", "d": "U2"}]
        fresh = [{"id": "a", "system": "S1", "user": "U1"}, {"id": "c", "system": "S3", "user": "U3"}]
        self.assertEqual(td.prompt_diffs(rows, fresh), ["b"])

    def test_prompt_diffs_extra_fresh_id_ignored(self):
        rows = [{"id": "a", "system": "S1", "d": "U1"}]
        fresh = [{"id": "a", "system": "S1", "user": "U1"}, {"id": "dropped", "system": "S3", "user": "U3"}]
        self.assertEqual(td.prompt_diffs(rows, fresh), [])

    def test_prompt_check_empty_val_fails(self):
        with tempfile.TemporaryDirectory() as run:
            td.write_jsonl(os.path.join(run, "train.jsonl"), [{"id": "a", "system": "S1", "d": "U1"}])
            td.write_jsonl(os.path.join(run, "val.jsonl"), [])
            real = td.cmd_game
            td.cmd_game = lambda a: td.write_jsonl(os.path.join(run, "verify.jsonl"),
                                                   [{"id": "a", "system": "S1", "user": "U1"}])
            try:
                with self.assertRaises(SystemExit):
                    td.cmd_prompt_check(argparse.Namespace(run=run))
            finally:
                td.cmd_game = real

    def test_decide_bad_rejects_bad_summary(self):
        with self.assertRaises(SystemExit):
            td.decide_bad(decide_output(3), 4)
        with self.assertRaises(SystemExit):
            td.decide_bad(decide_output(3).replace("wrong 3", "wrong 2"), 3)
        with self.assertRaises(SystemExit):
            td.decide_bad("no verdict\n", 0)

    def test_decide_branch_reads_log_file_with_run_name(self):
        with tempfile.TemporaryDirectory() as run:
            cases = [{"id": f"id{i}", "ctx": {}} for i in range(250)]
            calls = []
            log_path = os.path.join(os.path.expanduser("~/rg-sandbox/cache/trader-talk-data"),
                                    td.run_stem(run) + ".decide.log")

            def fake(*args, **kwargs):
                calls.append((args, kwargs))
                argv = args[0]
                self.assertNotIn("capture_output", kwargs)
                cmd = argv[-1]
                m = re.search(r"> (/cache/trader-talk-data/\S+)\.log 2>&1$", cmd)
                self.assertIsNotNone(m, cmd)
                target = os.path.join(os.path.expanduser("~/rg-sandbox/cache/trader-talk-data"),
                                      os.path.basename(m.group(1)) + ".log")
                os.makedirs(os.path.dirname(target), exist_ok=True)
                with open(target, "w", encoding="utf-8") as f:
                    f.write(decide_output(250))
                return argparse.Namespace(returncode=0)

            real = td.subprocess.run
            td.subprocess.run = fake
            try:
                bad, kinds = td.game_decide(argparse.Namespace(run=run, tests=None, branch="some-branch"), cases)
                self.assertEqual(kinds, {"direct": 0, "offer": 0})
            finally:
                td.subprocess.run = real
                if os.path.exists(log_path):
                    os.remove(log_path)
            self.assertEqual(len(calls), 1)
            cmd = calls[0][0][0][-1]
            self.assertIn("decide.in", cmd)
            self.assertIn("decide.log", cmd)
            stem = os.path.basename(run) + ".decide."
            self.assertIn(stem, cmd)
            self.assertEqual(len(bad), 250)

    def test_game_decide_branch_deletes_stale_log_and_fails_on_nonzero(self):
        box = os.path.expanduser("~/rg-sandbox/cache/trader-talk-data")
        os.makedirs(box, exist_ok=True)
        log_path = os.path.join(box, "heldout.decide.log")
        with open(log_path, "w", encoding="utf-8") as f:
            f.write("stale\n")
        real = td.subprocess.run
        td.subprocess.run = lambda *a, **k: argparse.Namespace(returncode=1)
        try:
            with self.assertRaises(SystemExit) as cm:
                td.game_decide(argparse.Namespace(run="heldout", tests=None, branch="b"), [{"id": "id0", "ctx": {}}])
        finally:
            td.subprocess.run = real
        self.assertIn("decide.log", str(cm.exception))
        self.assertFalse(os.path.exists(log_path))

    def test_game_decide_branch_no_new_log_fails(self):
        real = td.subprocess.run
        td.subprocess.run = lambda *a, **k: argparse.Namespace(returncode=0)
        try:
            with tempfile.TemporaryDirectory() as run:
                log_path = os.path.join(os.path.expanduser("~/rg-sandbox/cache/trader-talk-data"),
                                        td.run_stem(run) + ".decide.log")
                if os.path.exists(log_path):
                    os.remove(log_path)
                with self.assertRaises(SystemExit) as cm:
                    td.game_decide(argparse.Namespace(run=run, tests=None, branch="b"), [{"id": "id0", "ctx": {}}])
        finally:
            td.subprocess.run = real
        self.assertIn("decide.log", str(cm.exception))

    def test_game_decide_branch_nonzero_exit_with_verdict_accepts(self):
        def fake(*args, **kwargs):
            cmd = args[0][-1]
            m = re.search(r"> (/cache/trader-talk-data/\S+)\.log 2>&1$", cmd)
            target = os.path.join(os.path.expanduser("~/rg-sandbox/cache/trader-talk-data"),
                                  os.path.basename(m.group(1)) + ".log")
            os.makedirs(os.path.dirname(target), exist_ok=True)
            with open(target, "w", encoding="utf-8") as f:
                f.write(decide_output(1))
            return argparse.Namespace(returncode=1)

        real = td.subprocess.run
        td.subprocess.run = fake
        try:
            with tempfile.TemporaryDirectory() as run:
                bad, kinds = td.game_decide(argparse.Namespace(run=run, tests=None, branch="b"),
                                            [{"id": "id0", "ctx": {}}])
        finally:
            td.subprocess.run = real
        self.assertEqual(len(bad), 1)
        self.assertEqual(kinds, {"direct": 0, "offer": 0})

    def test_game_decide_branch_nonzero_exit_without_verdict_fails(self):
        def fake(*args, **kwargs):
            cmd = args[0][-1]
            m = re.search(r"> (/cache/trader-talk-data/\S+)\.log 2>&1$", cmd)
            target = os.path.join(os.path.expanduser("~/rg-sandbox/cache/trader-talk-data"),
                                  os.path.basename(m.group(1)) + ".log")
            os.makedirs(os.path.dirname(target), exist_ok=True)
            with open(target, "w", encoding="utf-8") as f:
                f.write("no verdict\n")
            return argparse.Namespace(returncode=1)

        real = td.subprocess.run
        td.subprocess.run = fake
        try:
            with tempfile.TemporaryDirectory() as run:
                with self.assertRaises(SystemExit) as cm:
                    td.game_decide(argparse.Namespace(run=run, tests=None, branch="b"),
                                   [{"id": "id0", "ctx": {}}])
        finally:
            td.subprocess.run = real
        self.assertIn("decide.log", str(cm.exception))

    def test_lines_refuses_filter_with_downstream_ids(self):
        with tempfile.TemporaryDirectory() as run:
            td.write_jsonl(os.path.join(run, "plan.jsonl"),
                           [{"id": "bad1", "kind": "chat", "sub": "a greeting", "style": "plain",
                             "ctx": {"action": "talk"}}])
            stand = os.path.join(run, "stand.jsonl")
            td.write_jsonl(stand, [{"key": "lines:bad1", "out": {"line": "good morning friend"}}])
            td.write_jsonl(os.path.join(run, "prompts.jsonl"), [{"id": "bad1"}])
            real = td.game_decide
            td.game_decide = lambda a, cases: ({"bad1": "game decides ... not ..."}, {"direct": 0, "offer": 0})
            try:
                with self.assertRaises(SystemExit):
                    td.main(["lines", run, "--stand-in", stand, "--branch", "b"])
            finally:
                td.game_decide = real
            self.assertIn("bad1", {r["id"] for r in td.jsonl(os.path.join(run, "cases.jsonl"))})

    def test_cmd_lines_drops_refuse_talk_mismatch_without_verify(self):
        with tempfile.TemporaryDirectory() as run:
            td.write_jsonl(os.path.join(run, "plan.jsonl"),
                           [{"id": "only", "kind": "refuse", "style": "plain",
                             "ctx": {"action": "refuse", "good": "egg", "side": "sell", "price": 5}}])
            stand = os.path.join(run, "stand.jsonl")
            td.write_jsonl(stand, [{"key": "lines:only", "out": {"line": "here take these eggs"}},
                                   {"key": "verify:only", "out": {"good": "eggs", "side": "buy"}}])
            real = td.game_decide
            msg = "game decides ('talk', '', 0, 'buy') not ('refuse', 'egg', 0, 'buy')"
            td.game_decide = lambda a, cases: ({"only": msg}, {"direct": 0, "offer": 0})
            try:
                buf = io.StringIO()
                with contextlib.redirect_stdout(buf):
                    td.main(["lines", run, "--stand-in", stand, "--branch", "b"])
            finally:
                td.game_decide = real
            self.assertEqual(td.jsonl(os.path.join(run, "cases.jsonl")), [])
            self.assertNotIn("blind verify", buf.getvalue())

    def test_lines_carry_visit_and_turn_from_plan(self):
        sells, buys = td.stock()
        plan = td.plan_rows(12, 7, sells, buys, kinds=["chat"], per_kind=12)
        words = ["alpha", "bravo", "charlie", "delta", "echo", "foxtrot", "golf", "hotel",
                 "india", "juliett", "kilo", "lima"]
        with tempfile.TemporaryDirectory() as run:
            td.write_jsonl(os.path.join(run, "plan.jsonl"), plan)
            stand = os.path.join(run, "stand.jsonl")
            td.write_jsonl(stand, [{"key": f"lines:{p['id']}", "out": {"line": f"hello from the {w} traveller"}}
                                   for p, w in zip(plan, words)])
            quiet("lines", run, "--stand-in", stand)
            cases = {c["id"]: c for c in td.jsonl(os.path.join(run, "cases.jsonl"))}
        self.assertEqual(set(cases), {p["id"] for p in plan})
        for p in plan:
            self.assertEqual(cases[p["id"]].get("visit"), p["visit"], p["id"])
            self.assertEqual(cases[p["id"]].get("turn"), p["turn"], p["id"])

    def test_lines_visit_turns_see_earlier_lines_with_4_workers(self):
        import threading
        sells, buys = td.stock()
        plan = td.plan_rows(16, 11, sells, buys, kinds=["chat"], per_kind=16)
        self.assertTrue(any(p["turn"] >= 1 for p in plan))  # a multi-turn visit exists
        prompts, prompts_lock = [], threading.Lock()

        class FakeTeacher:
            def __init__(self, a):
                self.workers = 4

            def ask(self, key, messages, schema, temperature, seed):
                with prompts_lock:
                    prompts.append((key, messages))
                words = ["apple orchard", "bravo harbour", "charlie meadow", "delta river",
                         "echo mountain", "foxtrot market", "golf valley", "hotel forest",
                         "india bridge", "juliett tower", "kilo garden", "lima desert",
                         "mike castle", "november plain", "oscar hill", "papa shore"]
                return {"line": f"the {words[int(key.removeprefix('lines:t').lstrip('0') or '0')]} traveller"}

            def each(self, items, fn):
                q, lock = list(reversed(items)), threading.Lock()

                def worker():
                    while True:
                        with lock:
                            if not q:
                                return
                            x = q.pop()
                        fn(x, lock)

                ws = [threading.Thread(target=worker) for _ in range(self.workers)]
                for w in ws:
                    w.start()
                for w in ws:
                    w.join()

        real = td.Teacher
        td.Teacher = FakeTeacher
        try:
            with tempfile.TemporaryDirectory() as run:
                td.write_jsonl(os.path.join(run, "plan.jsonl"), plan)
                quiet("lines", run, "--stand-in", os.path.join(run, "unused.jsonl"))
                cases = td.jsonl(os.path.join(run, "cases.jsonl"))
        finally:
            td.Teacher = real
        self.assertEqual({c["id"] for c in cases}, {p["id"] for p in plan})
        by_key = {k: m[1]["content"] for k, m in prompts}
        words = ["apple orchard", "bravo harbour", "charlie meadow", "delta river",
                 "echo mountain", "foxtrot market", "golf valley", "hotel forest",
                 "india bridge", "juliett tower", "kilo garden", "lima desert",
                 "mike castle", "november plain", "oscar hill", "papa shore"]
        for p in plan:
            if p["turn"] < 1:
                continue
            earlier = [f"the {words[int(q['id'][1:])]} traveller" for q in plan
                       if q["visit"] == p["visit"] and q["turn"] < p["turn"]]
            for line in earlier:
                self.assertIn(line, by_key[f"lines:{p['id']}"], p["id"])

    def test_cmd_history_lost_earlier_reply_marks_later_row_changed(self):
        def ok(id_):
            return {"id": id_, "attempt": 0, "grammar_ok": True, "why": "", "tokens": 1, "shown": f"reply {id_}"}
        cases = [
            {"id": "a0", "visit": "v0", "turn": 0, "player": "hello", "ctx": {"action": "talk"}},
            {"id": "a1", "visit": "v0", "turn": 1, "player": "again", "ctx": {"action": "talk"},
             "history": [{"d": "user a0", "reply": "reply a0"}]},
            {"id": "a2", "visit": "v0", "turn": 2, "player": "once more", "ctx": {"action": "talk"},
             "history": [{"d": "user a0", "reply": "reply a0"}, {"d": "user a1", "reply": "reply a1"}]},
        ]
        prompts = [{"id": i, "system": "sys", "user": f"user {i}", "history": []} for i in ("a0", "a1", "a2")]
        checked = [ok("a0"), dict(ok("a1"), grammar_ok=False, why="bad"), ok("a2")]  # a1 lost its accepted reply
        with tempfile.TemporaryDirectory() as run:
            td.write_jsonl(os.path.join(run, "cases.jsonl"), cases)
            td.write_jsonl(os.path.join(run, "prompts.jsonl"), prompts)
            td.write_jsonl(os.path.join(run, "checked.jsonl"), checked)
            for fn in ("replies.jsonl", "check.jsonl", "judge.jsonl"):
                td.write_jsonl(os.path.join(run, fn), [{"id": i, "attempt": 0} for i in ("a0", "a1", "a2")])
            real_build, real_decide = td.build, td.game_decide
            td.build = lambda a, changed, run_, name: [{"id": c["id"], "system": "sys",
                                                        "user": f"user {c['id']}", "history": []} for c in changed]
            td.game_decide = lambda a, cases: ({}, {"direct": 0, "offer": 0})
            try:
                quiet("history", run, "--tests", "unused")
            finally:
                td.build, td.game_decide = real_build, real_decide
            by_id = {c["id"]: c for c in td.jsonl(os.path.join(run, "cases.jsonl"))}
            self.assertNotIn("history", by_id["a2"])  # a1 not accepted: a2 keeps no history
            self.assertIn("history", by_id["a1"])  # a0 still accepted: a1 unchanged
            for fn in ("replies.jsonl", "check.jsonl", "checked.jsonl", "judge.jsonl"):
                self.assertEqual({r["id"] for r in td.jsonl(os.path.join(run, fn))}, {"a0", "a1"}, fn)
            self.assertEqual({r["id"]: r["history"] for r in td.jsonl(os.path.join(run, "prompts.jsonl"))}["a2"], [])

    def test_cmd_history_decide_rejects_row_after_history(self):
        def ok(id_):
            return {"id": id_, "attempt": 0, "grammar_ok": True, "why": "", "tokens": 1, "shown": f"reply {id_}"}
        cases = [
            {"id": "a0", "visit": "v0", "turn": 0, "player": "hello", "ctx": {"action": "talk"}},
            {"id": "a1", "visit": "v0", "turn": 1, "player": "ok then", "ctx": {"action": "talk"}},
        ]
        with tempfile.TemporaryDirectory() as run:
            td.write_jsonl(os.path.join(run, "cases.jsonl"), cases)
            td.write_jsonl(os.path.join(run, "prompts.jsonl"),
                           [{"id": i, "system": "sys", "user": f"user {i}", "history": []} for i in ("a0", "a1")])
            td.write_jsonl(os.path.join(run, "checked.jsonl"), [ok("a0"), ok("a1")])
            td.write_jsonl(os.path.join(run, "replies.jsonl"), [{"id": i, "attempt": 0} for i in ("a0", "a1")])
            td.write_jsonl(os.path.join(run, "judge.jsonl"), [{"id": i, "attempt": 0} for i in ("a0", "a1")])
            real_build, real_decide = td.build, td.game_decide
            td.build = lambda a, changed, run_, name: [{"id": c["id"], "system": "sys",
                                                        "user": f"user {c['id']}", "history": []} for c in changed]
            # "ok then" after history decides as accept, not talk: the row must go
            td.game_decide = lambda a, cases: ({"a1": "decides as accept, not talk"}, {"direct": 0, "offer": 0})
            try:
                quiet("history", run, "--tests", "unused")
            finally:
                td.build, td.game_decide = real_build, real_decide
            self.assertEqual([c["id"] for c in td.jsonl(os.path.join(run, "cases.jsonl"))], ["a0"])
            for fn in ("prompts.jsonl", "replies.jsonl", "checked.jsonl", "judge.jsonl"):
                self.assertEqual({r["id"] for r in td.jsonl(os.path.join(run, fn))}, {"a0"}, fn)

    def test_cmd_history_rejected_turn_rebuilt_out_of_later_history(self):
        def ok(id_):
            return {"id": id_, "attempt": 0, "grammar_ok": True, "why": "", "tokens": 1, "shown": f"reply {id_}"}
        cases = [
            {"id": "a0", "visit": "v0", "turn": 0, "player": "hello", "ctx": {"action": "talk"}},
            {"id": "a1", "visit": "v0", "turn": 1, "player": "ok then", "ctx": {"action": "talk"}},
            {"id": "a2", "visit": "v0", "turn": 2, "player": "once more", "ctx": {"action": "talk"}},
        ]
        with tempfile.TemporaryDirectory() as run:
            td.write_jsonl(os.path.join(run, "cases.jsonl"), cases)
            td.write_jsonl(os.path.join(run, "prompts.jsonl"),
                           [{"id": i, "system": "sys", "user": f"user {i}", "history": []} for i in ("a0", "a1", "a2")])
            td.write_jsonl(os.path.join(run, "checked.jsonl"), [ok(i) for i in ("a0", "a1", "a2")])
            for fn in ("replies.jsonl", "judge.jsonl"):
                td.write_jsonl(os.path.join(run, fn), [{"id": i, "attempt": 0} for i in ("a0", "a1", "a2")])
            real_build, real_decide = td.build, td.game_decide
            td.build = lambda a, changed, run_, name: [{"id": c["id"], "system": "sys",
                                                        "user": f"user {c['id']}", "history": []} for c in changed]
            calls = []

            def decide(a, cases_):
                calls.append([c["id"] for c in cases_])
                # Turn 1 is rejected only after history; a second round must reject nothing.
                return ({"a1": "decides as accept, not talk"}, {"direct": 0, "offer": 0}) if len(calls) == 1 else ({}, {"direct": 0, "offer": 0})

            td.game_decide = decide
            try:
                quiet("history", run, "--tests", "unused")
            finally:
                td.build, td.game_decide = real_build, real_decide
            by_id = {c["id"]: c for c in td.jsonl(os.path.join(run, "cases.jsonl"))}
            self.assertEqual(sorted(by_id), ["a0", "a2"])
            # a2's history is rebuilt without the rejected a1, and a2 was cleared downstream in round 2.
            self.assertEqual(by_id["a2"]["history"], [{"d": "user a0", "reply": "reply a0"}])
            self.assertEqual({r["id"] for r in td.jsonl(os.path.join(run, "replies.jsonl"))}, {"a0"})
            self.assertEqual({r["id"] for r in td.jsonl(os.path.join(run, "judge.jsonl"))}, {"a0"})

    def test_cmd_history_rejected_world_turn_still_holds_later_turn(self):
        def ok(id_):
            return {"id": id_, "attempt": 0, "grammar_ok": True, "why": "", "tokens": 1, "shown": f"reply {id_}"}
        cases = [
            {"id": "a0", "visit": "v0", "turn": 0, "player": "hello", "ctx": {"action": "talk"}},
            {"id": "a1", "visit": "v0", "turn": 1, "player": "what news", "world": True, "ctx": {"action": "talk"}},
            {"id": "a2", "visit": "v0", "turn": 2, "player": "once more", "ctx": {"action": "talk"}},
        ]
        with tempfile.TemporaryDirectory() as run:
            td.write_jsonl(os.path.join(run, "cases.jsonl"), cases)
            td.write_jsonl(os.path.join(run, "prompts.jsonl"),
                           [{"id": i, "system": "sys", "user": f"user {i}", "history": []} for i in ("a0", "a1", "a2")])
            td.write_jsonl(os.path.join(run, "checked.jsonl"), [ok(i) for i in ("a0", "a1", "a2")])
            td.write_jsonl(os.path.join(run, "replies.jsonl"), [{"id": i, "attempt": 0} for i in ("a0", "a1", "a2")])
            real_build, real_decide = td.build, td.game_decide
            td.build = lambda a, changed, run_, name: [{"id": c["id"], "system": "sys",
                                                        "user": f"user {c['id']}", "history": []} for c in changed]
            calls = []

            def decide(a, cases_):
                calls.append(1)
                return ({"a1": "bad label"}, {"direct": 0, "offer": 0}) if len(calls) == 1 else ({}, {"direct": 0, "offer": 0})

            td.game_decide = decide
            try:
                quiet("history", run, "--tests", "unused")
            finally:
                td.build, td.game_decide = real_build, real_decide
            by_id = {c["id"]: c for c in td.jsonl(os.path.join(run, "cases.jsonl"))}
            self.assertEqual(sorted(by_id), ["a0", "a2"])
            self.assertTrue(by_id["a2"].get("world"))  # stamped before a1 was rejected
            self.assertEqual(by_id["a2"]["history"], [{"d": "user a0", "reply": "reply a0"}])

    def test_cmd_history_latest_attempt_unchecked_ignores_older_check(self):
        def ok(id_, attempt):
            return {"id": id_, "attempt": attempt, "grammar_ok": True, "why": "", "tokens": 1,
                    "shown": f"reply {id_} attempt {attempt}"}
        cases = [
            {"id": "a0", "visit": "v0", "turn": 0, "player": "hello", "ctx": {"action": "talk"}},
            {"id": "a1", "visit": "v0", "turn": 1, "player": "again", "ctx": {"action": "talk"},
             "history": [{"d": "user a0", "reply": "reply a0 attempt 0"}]},
        ]
        with tempfile.TemporaryDirectory() as run:
            td.write_jsonl(os.path.join(run, "cases.jsonl"), cases)
            td.write_jsonl(os.path.join(run, "prompts.jsonl"),
                           [{"id": i, "system": "sys", "user": f"user {i}", "history": []} for i in ("a0", "a1")])
            # Only attempt 0 was game-checked; the latest reply is attempt 1, unchecked.
            td.write_jsonl(os.path.join(run, "checked.jsonl"), [ok("a0", 0), ok("a1", 0)])
            td.write_jsonl(os.path.join(run, "replies.jsonl"),
                           [{"id": "a0", "attempt": 1, "faults": [], "say": ["Fine day."]},
                            {"id": "a1", "attempt": 0, "faults": [], "say": ["Fine day."]}])
            real_build, real_decide = td.build, td.game_decide
            td.build = lambda a, changed, run_, name: [{"id": c["id"], "system": "sys",
                                                        "user": f"user {c['id']}", "history": []} for c in changed]
            td.game_decide = lambda a, cases: ({}, {"direct": 0, "offer": 0})
            try:
                quiet("history", run, "--tests", "unused")
            finally:
                td.build, td.game_decide = real_build, real_decide
            by_id = {c["id"]: c for c in td.jsonl(os.path.join(run, "cases.jsonl"))}
            self.assertNotIn("history", by_id["a1"])  # a0's latest attempt is unchecked: no history
            self.assertEqual({r["id"] for r in td.jsonl(os.path.join(run, "replies.jsonl"))}, {"a0"})

    def test_apply_history_needs_passed_reply_not_only_game_check(self):
        def ok(id_):
            return {"id": id_, "grammar_ok": True, "why": "", "tokens": 1, "shown": f"reply {id_}"}
        cases = [{"id": "a0", "visit": "v0", "turn": 0},
                 {"id": "a1", "visit": "v0", "turn": 1,
                  "history": [{"d": "user a0", "reply": "reply a0"}]}]
        prompts = {i: {"id": i, "user": f"user {i}"} for i in ("a0", "a1")}
        checked = {i: ok(i) for i in ("a0", "a1")}
        # game check passes, but the reply has faults: passed() would reject it, so no history
        replies = {"a0": {"id": "a0", "attempt": 0, "faults": ["bad"], "say": ["Fine day."]}}
        new, changed = td.apply_history(cases, prompts, checked, replies)
        self.assertNotIn("history", {r["id"]: r for r in new}["a1"])
        self.assertEqual(changed, ["a1"])  # old history dropped: downstream entries are stale
        # clean reply: history kept, nothing changed
        replies["a0"] = {"id": "a0", "attempt": 0, "faults": [], "say": ["Fine day."]}
        new2, changed2 = td.apply_history(cases, prompts, checked, replies)
        self.assertEqual({r["id"]: r for r in new2}["a1"]["history"],
                         [{"d": "user a0", "reply": "reply a0"}])
        self.assertEqual(changed2, [])

    def test_passed_drops_reply_bad(self):
        with tempfile.TemporaryDirectory() as run:
            ctx = {"action": "offer", "good": "bread", "side": "sell", "price": 10, "count": 1}
            td.write_jsonl(os.path.join(run, "cases.jsonl"),
                           [{"id": "bad", "cat": "offer", "ctx": ctx}, {"id": "good", "cat": "offer", "ctx": ctx}])
            td.write_jsonl(os.path.join(run, "replies.jsonl"),
                           [{"id": "bad", "attempt": 0, "mood": "warm", "say": ["Take the bread."], "faults": []},
                            {"id": "good", "attempt": 0, "mood": "warm", "say": ["Fresh in this morning."], "faults": []}])
            td.write_jsonl(os.path.join(run, "checked.jsonl"),
                           [{"id": i, "attempt": 0, "grammar_ok": True, "why": "", "tokens": 1} for i in ("bad", "good")])
            self.assertEqual(set(td.passed(run)), {"good"})

    def test_cmd_replies_requeues_reply_bad(self):
        with tempfile.TemporaryDirectory() as run:
            td.write_jsonl(os.path.join(run, "cases.jsonl"),
                           [{"id": "r1", "cat": "offer", "ctx": {"action": "offer", "good": "bread", "side": "sell", "price": 10, "count": 1}}])
            td.write_jsonl(os.path.join(run, "prompts.jsonl"),
                           [{"id": "r1", "system": "s", "user": "decided: offer/bread/sell/1\nthem: «could you let me have some bread»", "place": "p", "time": "t"}])
            td.write_jsonl(os.path.join(run, "replies.jsonl"),
                           [{"id": "r1", "attempt": 0, "mood": "warm", "say": ["Take the bread."], "faults": []}])
            stand = os.path.join(run, "stand.jsonl")
            td.write_jsonl(stand, [{"key": "replies:r1", "out": {"mood": "warm", "say": ["Fresh in this morning."]}}])
            with contextlib.redirect_stdout(io.StringIO()):
                td.main(["replies", run, "--stand-in", stand])
            self.assertEqual([r["attempt"] for r in td.jsonl(os.path.join(run, "replies.jsonl"))], [0, 1])

    def test_cmd_judge_keeps_only_decided_ok(self):
        with tempfile.TemporaryDirectory() as run:
            ctx = {"action": "talk"}
            td.write_jsonl(os.path.join(run, "cases.jsonl"),
                           [{"id": i, "cat": "chat", "ctx": ctx} for i in ("ok1", "no1", "nodec")])
            td.write_jsonl(os.path.join(run, "prompts.jsonl"),
                           [{"id": "ok1", "system": "s", "user": "decided: talk\nthem: hi"},
                            {"id": "no1", "system": "s", "user": "decided: talk\nthem: hi"},
                            {"id": "nodec", "system": "s", "user": "them: hi"}])
            td.write_jsonl(os.path.join(run, "replies.jsonl"),
                           [{"id": i, "attempt": 0, "mood": "warm", "say": ["Fine day."], "faults": []} for i in ("ok1", "no1", "nodec")])
            td.write_jsonl(os.path.join(run, "checked.jsonl"),
                           [{"id": i, "attempt": 0, "grammar_ok": True, "why": "", "tokens": 1} for i in ("ok1", "no1", "nodec")])
            stand = os.path.join(run, "stand.jsonl")
            td.write_jsonl(stand, [{"key": f"judge:{q}:ok1", "out": {q: True}} for q in ("decision", "opener", "sense")]
                                   + [{"key": "judge:decision:no1", "out": {"decision": False}},
                                      {"key": "judge:decision:nodec", "out": {"decision": True}}])
            with contextlib.redirect_stdout(io.StringIO()):
                td.main(["judge", run, "--stand-in", stand])
            rows = td.jsonl(os.path.join(run, "judge.jsonl"))
            self.assertEqual([r["id"] for r in rows], ["ok1", "no1"])
            self.assertEqual([r["ok"] for r in rows], [True, False])
            self.assertEqual(rows[0], {"id": "ok1", "attempt": 0, "ok": True,
                                       "decision": True, "opener": True, "sense": True})
            self.assertEqual(rows[1], {"id": "no1", "attempt": 0, "ok": False, "decision": False})

    def test_cmd_judge_missing_stand_in_writes_no_row_then_rerun_writes_it(self):
        with tempfile.TemporaryDirectory() as run:
            td.write_jsonl(os.path.join(run, "cases.jsonl"), [{"id": "ok1", "cat": "chat", "ctx": {"action": "talk"}}])
            td.write_jsonl(os.path.join(run, "prompts.jsonl"), [{"id": "ok1", "system": "s", "user": "decided: talk\nthem: hi"}])
            td.write_jsonl(os.path.join(run, "replies.jsonl"), [{"id": "ok1", "attempt": 0, "mood": "warm", "say": ["Fine day."], "faults": []}])
            td.write_jsonl(os.path.join(run, "checked.jsonl"), [{"id": "ok1", "attempt": 0, "grammar_ok": True, "why": "", "tokens": 1}])
            stand = os.path.join(run, "stand.jsonl")
            td.write_jsonl(stand, [])
            with contextlib.redirect_stdout(io.StringIO()):
                td.main(["judge", run, "--stand-in", stand])
            self.assertEqual(td.jsonl(os.path.join(run, "judge.jsonl")), [])
            td.write_jsonl(stand, [{"key": f"judge:{q}:ok1", "out": {q: True}} for q in ("decision", "opener", "sense")])
            with contextlib.redirect_stdout(io.StringIO()):
                td.main(["judge", run, "--stand-in", stand])
            self.assertEqual(td.jsonl(os.path.join(run, "judge.jsonl")), [{"id": "ok1", "attempt": 0, "ok": True, "decision": True, "opener": True, "sense": True}])

    def test_judge_messages_second_question(self):
        msgs = td.judge_messages({"system": "s", "user": "decided: talk\nthem: hi"}, {"say": ["Fine day."]}, question="opener")
        self.assertIn("Does the first sentence of the reply mean something as an answer", msgs[1]["content"])
        self.assertIn("Set opener to true only for yes", msgs[1]["content"])
        sense = td.judge_messages({"system": "s", "user": "decided: talk\nthem: hi"}, {"say": ["Fine day."]}, question="sense")
        self.assertIn("Does every sentence of the reply mean something", sense[1]["content"])
        self.assertNotIn("Does the first sentence", sense[1]["content"])

    def test_judge_ok_needs_both_questions(self):
        self.assertTrue(td.judge_ok({"decision": True, "opener": True}))
        self.assertFalse(td.judge_ok({"decision": True, "opener": True, "sense": False}))
        self.assertFalse(td.judge_ok({"decision": False, "opener": True, "sense": True}))
        self.assertTrue(td.judge_ok({"decision": True, "opener": True, "sense": True}))

    def test_cmd_judge_prints_per_question_rejections(self):
        with tempfile.TemporaryDirectory() as run:
            ctx = {"action": "talk"}
            td.write_jsonl(os.path.join(run, "cases.jsonl"),
                           [{"id": i, "cat": "chat", "ctx": ctx} for i in ("both", "notakes", "nook")])
            td.write_jsonl(os.path.join(run, "prompts.jsonl"),
                           [{"id": i, "system": "s", "user": "decided: talk\nthem: hi"} for i in ("both", "notakes", "nook")])
            td.write_jsonl(os.path.join(run, "replies.jsonl"),
                           [{"id": i, "attempt": 0, "mood": "warm", "say": ["Fine day."], "faults": []} for i in ("both", "notakes", "nook")])
            td.write_jsonl(os.path.join(run, "checked.jsonl"),
                           [{"id": i, "attempt": 0, "grammar_ok": True, "why": "", "tokens": 1} for i in ("both", "notakes", "nook")])
            stand = os.path.join(run, "stand.jsonl")
            td.write_jsonl(stand, [{"key": f"judge:{q}:both", "out": {q: True}} for q in ("decision", "opener", "sense")]
                                   + [{"key": "judge:decision:notakes", "out": {"decision": True}},
                                      {"key": "judge:opener:notakes", "out": {"opener": False}},
                                      {"key": "judge:decision:nook", "out": {"decision": False}}])
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                td.main(["judge", run, "--stand-in", stand, "--stop-share", "1"])
            self.assertIn("judge rejections: decision=1, opener=1, sense=0, history=0, insult=0, world_ok=0", buf.getvalue())
            rows = {r["id"]: r for r in td.jsonl(os.path.join(run, "judge.jsonl"))}
            self.assertEqual(rows["both"], {"id": "both", "attempt": 0, "ok": True,
                                            "decision": True, "opener": True, "sense": True})
            self.assertEqual(rows["notakes"], {"id": "notakes", "attempt": 0, "ok": False,
                                               "decision": True, "opener": False})
            self.assertEqual(rows["nook"], {"id": "nook", "attempt": 0, "ok": False, "decision": False})

    def test_lines_without_tests_or_branch_skips_decide(self):
        with tempfile.TemporaryDirectory() as run:
            td.write_jsonl(os.path.join(run, "plan.jsonl"), [])
            stand = os.path.join(run, "stand.jsonl")
            td.write_jsonl(stand, [])
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                td.main(["lines", run, "--stand-in", stand])
            self.assertIn("decide check skipped", buf.getvalue())
        self.assertIn("--tests", td.__doc__)
        self.assertIn("--branch", td.__doc__)

    @unittest.skipUnless(os.environ.get("TESTS"), "needs TESTS=<game_tests>")
    def test_decide_filter_keeps_matching_drops_differing(self):
        sells, buys = td.stock()
        with tempfile.TemporaryDirectory() as run:
            cases = [
                {"id": "talk1", "cat": "chat", "schema": "trader_talk", "player": "good morning to you",
                 "ctx": td.context("talk", "", 0, "", "neutral", sells, buys)},
                {"id": "accept1", "cat": "accept", "schema": "trader_talk", "player": "good morning to you",
                 "ctx": td.context("accept", "egg", 2, "sell", "neutral", sells, buys)},
            ]
            bad, kinds = td.game_decide(argparse.Namespace(run=run, tests=game_tests_path(), branch=None), cases)
            self.assertEqual(set(bad), {"accept1"})
            self.assertEqual(kinds, {"direct": 0, "offer": 0})

    @unittest.skipUnless(os.environ.get("TESTS"), "needs TESTS=<game_tests>")
    def test_pipeline_against_the_game(self):
        game = game_tests_path()
        with tempfile.TemporaryDirectory() as run:
            def read(name):
                return td.jsonl(os.path.join(run, name))

            quiet("plan", run, "--examples", "8", "--seed", "5", "--tests", game)
            canned, seen = [], {}
            for p in read("plan.jsonl"):
                i = seen[p["kind"]] = seen.get(p["kind"], -1) + 1
                # Accept/counter/refuse phrasing follows the side (sell: player takes; buy: player sells),
                # so the game decides the planned action; other kinds cycle their lines.
                if p["kind"] in ("accept", "counter"):
                    line = LINES[p["kind"]][0 if p["ctx"].get("side") == "sell" else 1]
                elif p["kind"] == "refuse":
                    line = LINES["refuse"][0 if p["ctx"].get("side") == "sell" else 1]
                else:
                    line = LINES[p["kind"]][i % len(LINES[p["kind"]])]
                mood, say = REPLIES[p["kind"]][i % len(REPLIES[p["kind"]])]
                # Trade lines name the plan row's count, good and (for accept/counter) price,
                # so the game decides as planned: accept at the plan price, counter outside it.
                if "%s" in line:
                    price = p["ctx"].get("price", 0)
                    if p["kind"] == "counter":
                        price = 1 if p["ctx"].get("side") == "sell" else price + 100
                    args = (COUNT_WORDS[p["ctx"].get("count", 1)], p["ctx"]["good"])
                    line = line % (args + (price,)) if line.count("%s") == 3 else line % args
                canned += [{"key": "lines:" + p["id"], "out": {"line": line}},
                           {"key": "replies:" + p["id"], "out": {"mood": mood, "say": say}},
                           *[{"key": f"judge:{q}:" + p["id"], "out": {td.judge_field(q): True}} for q in ("decision", "opener", "sense", "history", "insult", "world")]]
            stand = os.path.join(run, "stand-in.jsonl")
            td.write_jsonl(stand, canned)
            n = len(read("plan.jsonl"))
            quiet("lines", run, "--stand-in", stand)
            self.assertEqual(len(read("cases.jsonl")), n)
            quiet("game", run, "prompts", "--tests", game)
            self.assertEqual(len(read("prompts.jsonl")), n)
            self.assertEqual([r["id"] for r in read("probe.jsonl")], [r["id"] for r in td.jsonl(td.PROBE)])
            quiet("replies", run, "--stand-in", stand)
            model = os.environ.get("TALK_MODEL")  # a .rbm: the replies' token counts are checked too
            if model:
                quiet("game", run, "check", "--tests", game, "--model", model)
                self.assertTrue(all(r["tokens"] > 1 for r in read("checked.jsonl")))
            else:  # no model, no token counts: run the game's other checks and stand a count in
                with contextlib.redirect_stdout(io.StringIO()):
                    td.cmd_game(argparse.Namespace(run=run, phase="check", tests=game, branch=None, model=None))
                td.write_jsonl(os.path.join(run, "checked.jsonl"), [dict(r, tokens=2) for r in read("checked.jsonl")])
            bad = [r for r in read("checked.jsonl") if not td.game_ok(r)]
            self.assertEqual(bad, [])
            quiet("judge", run, "--stand-in", stand)
            quiet("history", run, "--tests", game)
            quiet("replies", run, "--stand-in", stand)
            with contextlib.redirect_stdout(io.StringIO()):
                td.cmd_game(argparse.Namespace(run=run, phase="check", tests=game, branch=None, model=None))
            td.write_jsonl(os.path.join(run, "checked.jsonl"), [dict(r, tokens=2) for r in read("checked.jsonl")])
            bad = [r for r in read("checked.jsonl") if not td.game_ok(r)]
            self.assertEqual(bad, [])
            quiet("judge", run, "--stand-in", stand)
            quiet("assemble", run)
            quiet("game", run, "verify", "--tests", game)
            train, val = read("train.jsonl"), read("val.jsonl")
            world = read("world.jsonl") if os.path.exists(os.path.join(run, "world.jsonl")) else []
            self.assertEqual(len(train) + len(val) + len(world), n)
            for e in train + val:
                self.assertNotIn("Example,", e["system"])
                self.assertNotIn("<think>", e["system"] + e["d"])
            prompts = {r["id"]: r for r in read("verify.jsonl")}  # dicts: history compared too
            self.assertEqual(tg.prompt_differences(train + val, prompts), 0)
            self.assertEqual(tg.rule_breaks(train + val), 0)
            train[0]["system"] += " "
            self.assertEqual(tg.prompt_differences(train + val, prompts), 1)

    def test_plan_without_tests_or_branch_fails(self):
        with tempfile.TemporaryDirectory() as run:
            with self.assertRaises(SystemExit):
                td.main(["plan", run])
        self.assertIn("plan needs --tests or --branch", td.__doc__)

    def test_heldout_uses_game_rule_prices_in_temp_run(self):
        recorded = {}
        real_prices, real_build = td.game_rule_prices, td.build

        def fake_prices(a, sells, buys):
            recorded["run"] = a.run
            return {("salt", "sell", "neutral"): 99}

        td.game_rule_prices = fake_prices
        td.build = lambda a, out, *args, **kw: [{"place": "p", "time": "t"} for _ in out]
        try:
            with tempfile.TemporaryDirectory() as run:
                lines = os.path.join(run, "lines.jsonl")
                out = os.path.join(run, "out.jsonl")
                td.write_jsonl(lines, [{"id": "h1", "cat": "accept", "action": "accept", "good": "salt",
                                        "count": 1, "side": "sell", "player": "salt please"}])
                td.cmd_heldout(argparse.Namespace(lines=lines, out=out, tests="t", branch=None))
                rows = td.jsonl(out)
        finally:
            td.game_rule_prices, td.build = real_prices, real_build
        self.assertEqual(rows[0]["ctx"]["price"], 99)
        self.assertTrue(recorded["run"].startswith(tempfile.gettempdir()))
        self.assertNotEqual(recorded["run"], os.path.dirname(os.path.abspath(out)))

    def test_game_rule_prices_branch_deletes_stale_log_and_fails_on_nonzero(self):
        box = os.path.expanduser("~/rg-sandbox/cache/trader-talk-data")
        os.makedirs(box, exist_ok=True)
        log_path = os.path.join(box, "heldout.price.log")
        with open(log_path, "w", encoding="utf-8") as f:
            f.write("stale\n")
        real = td.subprocess.run
        td.subprocess.run = lambda *a, **k: argparse.Namespace(returncode=1)
        try:
            with self.assertRaises(SystemExit):
                td.game_rule_prices(argparse.Namespace(run="heldout", tests=None, branch="b"), {"salt": (8, 10)}, {})
        finally:
            td.subprocess.run = real
        self.assertFalse(os.path.exists(log_path))

    def test_game_rule_prices_branch_rewrites_log(self):
        sells, buys = td.stock()
        combos = [(good, side, tier) for good in list(sells) + list(buys)
                  for side in ("sell", "buy") for tier, _ in td.TIERS]
        box = os.path.expanduser("~/rg-sandbox/cache/trader-talk-data")
        os.makedirs(box, exist_ok=True)

        def fake(*args, **kwargs):
            cmd = args[0][-1]
            m = re.search(r"> (/cache/trader-talk-data/\S+)\.log 2>&1$", cmd)
            target = os.path.join(box, os.path.basename(m.group(1)) + ".log")
            with open(target, "w", encoding="utf-8") as f:
                for i in range(len(combos)):
                    f.write(f"PRICE p{i} {i + 1}\n")
                f.write(f"TRADERTALKPRICE rows {len(combos)}\n")
            return argparse.Namespace(returncode=0)

        real = td.subprocess.run
        td.subprocess.run = fake
        try:
            with tempfile.TemporaryDirectory() as run:
                prices = td.game_rule_prices(argparse.Namespace(run=run, tests=None, branch="b"), sells, buys)
        finally:
            td.subprocess.run = real
        self.assertEqual(prices, {combo: i + 1 for i, combo in enumerate(combos)})


    def test_card_counts_reject_rate_and_provenance(self):
        def row(i, intent, split):
            return {"id": i, "system": "S", "d": "D", "target": "warm\nHi.\n", "parsed": {},
                    "meta": {"intent": intent, "adversarial": None}, "split": split}

        with tempfile.TemporaryDirectory() as run:
            def dump(name, rows):
                with open(os.path.join(run, name), "w", encoding="utf-8") as f:
                    for r in rows:
                        f.write(json.dumps(r) + "\n")

            dump("prompts.jsonl", [{"id": i} for i in ("a", "b", "c", "d")])
            dump("plan.jsonl", [{"kind": "offer"}] * 3 + [{"kind": "chat"}])
            dump("train.jsonl", [row("a", "offer", "train"), row("b", "offer", "train")])
            dump("val.jsonl", [row("c", "chat", "val")])
            with open(os.path.join(run, "teacher-model.txt"), "w", encoding="utf-8") as f:
                f.write("ep1 qwen-a\nep1 qwen-a\nep2 qwen-b\n")
            dump("replies.jsonl", [{"id": i, "attempt": 0, "mood": "warm", "say": ["Hi."], "faults": ["x"] if i == "b" else []}
                                   for i in ("a", "b", "c", "d")])
            dump("checked.jsonl", [{"id": i, "attempt": 0, "grammar_ok": i != "c", "why": "", "tokens": 5}
                                   for i in ("a", "b", "c", "d")])
            dump("judge.jsonl", [{"id": i, "attempt": 0, "ok": True} for i in ("a", "b", "c")])
            with contextlib.redirect_stdout(io.StringIO()):
                td.main(["card", run])
            with open(os.path.join(run, "card.json"), encoding="utf-8") as f:
                raw = f.read()
            card = json.loads(raw)
        self.assertEqual(card["teacher_models"], ["ep1 qwen-a", "ep2 qwen-b"])
        self.assertEqual(card["train"], 2)
        self.assertEqual(card["val"], 1)
        self.assertEqual(card["train_by_intent"], {"offer": 2})
        self.assertEqual(card["val_by_intent"], {"chat": 1})
        self.assertEqual(card["planned_vs_kept"], {"chat": {"planned": 1, "kept": 1, "held_world": 0}, "offer": {"planned": 3, "kept": 2, "held_world": 0}})
        self.assertEqual(card["reply_attempts"], 4)
        self.assertEqual(card["reply_rejected"], 3)
        self.assertEqual(card["reply_reject_rate"], 0.75)
        self.assertEqual(card["provenance"]["generated_by"], "tools/ai/trader_talk_data.py card")
        self.assertEqual(card["provenance"]["files"]["train"], 2)
        self.assertNotIn("warm\nHi", raw)

    def test_card_refuses_claude_author(self):
        with tempfile.TemporaryDirectory() as run:
            def dump(name, rows):
                with open(os.path.join(run, name), "w", encoding="utf-8") as f:
                    for r in rows:
                        f.write(json.dumps(r) + "\n")

            dump("prompts.jsonl", [{"id": "claude-row"}])
            for name in ("plan.jsonl", "replies.jsonl", "checked.jsonl", "judge.jsonl"):
                dump(name, [])
            dump("train.jsonl", [{"id": "claude-row", "system": "S", "d": "D", "target": "warm\nHi.\n", "parsed": {},
                                  "meta": {"intent": "offer", "adversarial": None, "author": "claude"}, "split": "train"}])
            dump("val.jsonl", [])
            err = io.StringIO()
            with contextlib.redirect_stderr(err), self.assertRaises(SystemExit) as cm:
                td.main(["card", run])
        self.assertEqual(cm.exception.code, 1)
        self.assertIn("claude-row", err.getvalue())

    def test_card_refuses_missing_prompt_id(self):
        with tempfile.TemporaryDirectory() as run:
            def dump(name, rows):
                with open(os.path.join(run, name), "w", encoding="utf-8") as f:
                    for r in rows:
                        f.write(json.dumps(r) + "\n")

            dump("prompts.jsonl", [{"id": "other"}])
            for name in ("plan.jsonl", "replies.jsonl", "checked.jsonl", "judge.jsonl"):
                dump(name, [])
            dump("train.jsonl", [{"id": "ghost", "system": "S", "d": "D", "target": "warm\nHi.\n", "parsed": {},
                                  "meta": {"intent": "offer", "adversarial": None}, "split": "train"}])
            dump("val.jsonl", [])
            err = io.StringIO()
            with contextlib.redirect_stderr(err), self.assertRaises(SystemExit) as cm:
                td.main(["card", run])
        self.assertEqual(cm.exception.code, 1)
        self.assertIn("ghost", err.getvalue())

    def test_card_refuses_missing_required_file(self):
        required = ("plan.jsonl", "prompts.jsonl", "replies.jsonl", "checked.jsonl", "judge.jsonl", "train.jsonl", "val.jsonl")
        for missing in required:
            with self.subTest(missing=missing), tempfile.TemporaryDirectory() as run:
                for name in required:
                    if name != missing:
                        with open(os.path.join(run, name), "w", encoding="utf-8") as f:
                            f.write("{}\n" if name == "prompts.jsonl" else "")
                err = io.StringIO()
                with contextlib.redirect_stderr(err), self.assertRaises(SystemExit) as cm:
                    td.main(["card", run])
                self.assertEqual(cm.exception.code, 1)
                self.assertIn(missing, err.getvalue())
                self.assertFalse(os.path.exists(os.path.join(run, "card.json")))


    def test_line_attempts_saved_to_rejected(self):
        with tempfile.TemporaryDirectory() as run:
            ctx = {"action": "offer", "good": "egg", "side": "sell", "price": 5, "count": 1}
            td.write_jsonl(os.path.join(run, "plan.jsonl"),
                           [{"id": "p1", "kind": "offer", "style": "plain", "ctx": ctx},
                            {"id": "p2", "kind": "offer", "style": "plain", "ctx": ctx}])
            stand = os.path.join(run, "stand.jsonl")
            # p1 has no stand-in key, so every attempt returns None; p2's line has a fault (no good named).
            td.write_jsonl(stand, [{"key": "lines:p2", "out": {"line": "hello there"}}])
            with contextlib.redirect_stdout(io.StringIO()):
                td.main(["lines", run, "--stand-in", stand])
            rows = td.jsonl(os.path.join(run, "rejected.jsonl"))
            self.assertTrue(all(r["stage"] == "line" and r["cat"] == "offer" and r["ctx"] == ctx for r in rows))
            missing = [r for r in rows if r["id"] == "p1"]
            self.assertEqual([r["attempt"] for r in missing], [0, 1, 2])
            self.assertTrue(all(r["reason"] == "no teacher output" and r["player"] == "" for r in missing))
            fault = [r for r in rows if r["id"] == "p2"]
            self.assertEqual([r["attempt"] for r in fault], [0, 1, 2])
            self.assertTrue(all(r["player"] == "hello there" and r["reason"] == "good not named" for r in fault))

    def test_decide_rejects_saved_with_game(self):
        with tempfile.TemporaryDirectory() as run:
            ctx = {"action": "accept", "good": "eggs", "side": "sell", "price": 5, "count": 2}
            td.write_jsonl(os.path.join(run, "plan.jsonl"),
                           [{"id": "x", "kind": "accept", "style": "plain", "ctx": ctx}])
            stand = os.path.join(run, "stand.jsonl")
            td.write_jsonl(stand, [{"key": "lines:x", "out": {"line": "deal then, the eggs at that price"}}])

            def fake_decide(a, cases):
                a.game_decisions = {"x": ("accept", "eggs", 2, 5, "sell")}
                return {"x": "game decides ('offer', 'eggs', 2, 'sell') not ('accept', 'eggs', 2, 'sell')"}, {"direct": 0, "offer": 0}
            real = td.game_decide
            td.game_decide = fake_decide
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    td.main(["lines", run, "--stand-in", stand, "--branch", "b"])
            finally:
                td.game_decide = real
            rows = [r for r in td.jsonl(os.path.join(run, "rejected.jsonl")) if r["stage"] == "decide"]
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["stage"], "decide")
            self.assertEqual(rows[0]["id"], "x")
            self.assertEqual(rows[0]["cat"], "accept")
            self.assertEqual(rows[0]["player"], "deal then, the eggs at that price")
            self.assertEqual(rows[0]["ctx"], ctx)
            self.assertTrue(rows[0]["reason"])
            self.assertEqual(rows[0]["game"], {"action": "accept", "good": "eggs", "count": 2, "price": 5, "side": "sell"})

    def test_line_messages_kind_rules(self):
        def msgs(kind, good, side, price, count=1):
            return td.line_messages({"kind": kind, "style": "plain",
                                     "ctx": {"good": good, "side": side, "price": price, "count": count}})[1]["content"]
        accept_sell = msgs("accept", "salt", "sell", 10, 3)
        self.assertIn('MUST START with exactly "I\'ll take".', accept_sell)
        self.assertIn("10 copper each", accept_sell)
        self.assertIn("MUST START", accept_sell)
        accept_buy = msgs("accept", "wool", "buy", 28, 2)
        self.assertIn('MUST START with exactly "I\'ll sell you".', accept_buy)
        self.assertIn("28 copper each", accept_buy)
        counter_buy = msgs("counter", "wool", "buy", 28, 1)
        self.assertIn("29 copper each", counter_buy)
        self.assertIn('"I\'m selling"', counter_buy)
        self.assertIn('"I\'ll sell you"', counter_buy)
        self.assertIn('never "I want"', counter_buy)
        counter_sell = msgs("counter", "salt", "sell", 10, 2)
        self.assertIn("8 copper each", counter_sell)
        self.assertNotIn('"I\'m selling"', counter_sell)
        self.assertNotIn('"I\'ll sell you"', counter_sell)
        offer_buy = msgs("offer", "wool", "buy", 28, 3)
        self.assertIn("never pair or pairs", offer_buy)
        self.assertIn('"I\'m selling 3 wool"', offer_buy)
        self.assertIn('"Would you buy my 3 wool?"', offer_buy)
        self.assertIn("never pair or pairs", msgs("offer", "salt", "sell", 10, 2))
        refuse_buy = msgs("refuse", "wool", "buy", 28)
        self.assertIn('"I\'m selling"', refuse_buy)
        self.assertIn('"I\'ll sell you"', refuse_buy)
        self.assertIn('"Will you buy my"', refuse_buy)
        refuse_sell = msgs("refuse", "salt", "sell", 10)
        self.assertIn('"Can I buy"', refuse_sell)
        self.assertIn('"Sell me"', refuse_sell)
        self.assertIn('never the words "to sell"', refuse_sell)

    def test_lines_rejected_round1_accepted_round2(self):
        calls = {"decide": 0}
        def ask(self, key, messages, schema, temperature, seed):
            if "A line like" in messages[1]["content"]:
                return {"line": "I'll take 2 eggs at 5 copper each"}
            return {"line": "bad line about eggs"}
        def decide(a, cases):
            calls["decide"] += 1
            if calls["decide"] == 1:
                return {c["id"]: "bad" for c in cases}, {"direct": 0, "offer": 0}
            return {}, {"direct": 1, "offer": 0}
        with tempfile.TemporaryDirectory() as run:
            ctx = {"action": "accept", "good": "eggs", "side": "sell", "price": 5, "count": 2}
            td.write_jsonl(os.path.join(run, "plan.jsonl"),
                           [{"id": "x", "kind": "accept", "style": "plain", "ctx": ctx}])
            stand = os.path.join(run, "stand.jsonl"); td.write_jsonl(stand, [])
            real_ask, real_decide = td.Teacher.ask, td.game_decide
            td.Teacher.ask, td.game_decide = ask, decide
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    td.main(["lines", run, "--stand-in", stand, "--branch", "b"])
            finally:
                td.Teacher.ask, td.game_decide = real_ask, real_decide
            self.assertIn("x", {r["id"] for r in td.jsonl(os.path.join(run, "cases.jsonl"))})
            self.assertEqual(calls["decide"], 2)

    def test_lines_round_limit(self):
        state = {"ask": 0, "decide": 0}
        def ask(self, key, messages, schema, temperature, seed):
            state["ask"] += 1
            words = ["zebra quarry", "mango harbor", "velvet canyon", "onyx meadow", "plum valley",
                     "crimson ridge", "amber grove", "ivory shore", "scarlet plain", "jade hollow"]
            return {"line": f"{words[state['ask'] % len(words)]} eggs please"}
        def decide(a, cases):
            state["decide"] += 1
            return {c["id"]: "bad" for c in cases}, {"direct": 0, "offer": 0}
        with tempfile.TemporaryDirectory() as run:
            ctx = {"action": "accept", "good": "eggs", "side": "sell", "price": 5, "count": 2}
            td.write_jsonl(os.path.join(run, "plan.jsonl"),
                           [{"id": "x", "kind": "accept", "style": "plain", "ctx": ctx}])
            stand = os.path.join(run, "stand.jsonl"); td.write_jsonl(stand, [])
            real_ask, real_decide = td.Teacher.ask, td.game_decide
            td.Teacher.ask, td.game_decide = ask, decide
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    td.main(["lines", run, "--stand-in", stand, "--branch", "b"])
            finally:
                td.Teacher.ask, td.game_decide = real_ask, real_decide
            self.assertEqual(state["decide"], 3)
            self.assertEqual(td.jsonl(os.path.join(run, "cases.jsonl")), [])

    def test_lines_reask_seeds_unique(self):
        seeds = []
        def ask(self, key, messages, schema, temperature, seed):
            seeds.append(seed)
            return {"line": f"zebra quarry {len(seeds)} please"}
        def decide(a, cases):
            return {c["id"]: "bad" for c in cases}, {"direct": 0, "offer": 0}
        with tempfile.TemporaryDirectory() as run:
            ctx = {"action": "accept", "good": "eggs", "side": "sell", "price": 5, "count": 2}
            td.write_jsonl(os.path.join(run, "plan.jsonl"),
                           [{"id": "x", "kind": "accept", "style": "plain", "ctx": ctx}])
            stand = os.path.join(run, "stand.jsonl"); td.write_jsonl(stand, [])
            real_ask, real_decide = td.Teacher.ask, td.game_decide
            td.Teacher.ask, td.game_decide = ask, decide
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    td.main(["lines", run, "--stand-in", stand, "--branch", "b"])
            finally:
                td.Teacher.ask, td.game_decide = real_ask, real_decide
        self.assertEqual(len(seeds), len(set(seeds)))
        self.assertGreaterEqual(len(seeds), 3)

    def test_judge_not_ok_row_kept(self):
        with tempfile.TemporaryDirectory() as run:
            ctx = {"action": "talk"}
            td.write_jsonl(os.path.join(run, "cases.jsonl"),
                           [{"id": i, "cat": "chat", "ctx": ctx} for i in ("ok1", "no1")])
            td.write_jsonl(os.path.join(run, "prompts.jsonl"),
                           [{"id": i, "system": "s", "user": "decided: talk\nthem: hi"} for i in ("ok1", "no1")])
            td.write_jsonl(os.path.join(run, "replies.jsonl"),
                           [{"id": i, "attempt": 0, "mood": "warm", "say": ["Fine day."], "faults": []} for i in ("ok1", "no1")])
            td.write_jsonl(os.path.join(run, "checked.jsonl"),
                           [{"id": i, "attempt": 0, "grammar_ok": True, "why": "", "tokens": 1} for i in ("ok1", "no1")])
            stand = os.path.join(run, "stand.jsonl")
            td.write_jsonl(stand, [{"key": f"judge:{q}:ok1", "out": {q: True}} for q in ("decision", "opener", "sense")] + [{"key": "judge:decision:no1", "out": {"decision": False}}])
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                td.main(["judge", run, "--stand-in", stand, "--stop-share", "1"])
            rows = td.jsonl(os.path.join(run, "judge.jsonl"))
            self.assertEqual({r["id"]: r["ok"] for r in rows}, {"ok1": True, "no1": False})
            self.assertIn("1 ok, 1 not ok", buf.getvalue())



    def test_plan_visits(self):
        sells, buys = td.stock()
        rows = td.plan_rows(200, 1, sells, buys)
        self.assertGreaterEqual(len(rows), 200)
        for r in rows:
            self.assertIn("visit", r)
            self.assertIn("turn", r)
            self.assertIn(r["ctx"]["place"], ("the market", "in the flower meadow (meadow)"))
            self.assertRegex(r["ctx"]["time"], r"^day (1[01][0-9]|120|[1-9][0-9]?), (morning|noon|afternoon|evening|night)$")
        visits = {}
        for r in rows:
            visits.setdefault(r["visit"], []).append(r)
        seen = set()
        for visit, group in visits.items():
            self.assertEqual([r["turn"] for r in group], list(range(len(group))))
            self.assertEqual({r["ctx"]["tier"] for r in group}, {group[0]["ctx"]["tier"]})
            self.assertEqual({r["ctx"]["place"] for r in group}, {group[0]["ctx"]["place"]})
            self.assertEqual({r["ctx"]["time"] for r in group}, {group[0]["ctx"]["time"]})
            self.assertEqual({r["ctx"]["name"] for r in group}, {"Otto"})
            self.assertLessEqual(max(r["turn"] for r in group), 3)
            # contiguous: visit ids appear in order, no interleaving
            first = rows.index(group[0])
            self.assertEqual(rows[first:first + len(group)], group)
        frac = sum(1 for r in rows if r["turn"] >= 1) / len(rows)
        self.assertGreater(frac, 0.28)  # later turns about a third
        self.assertLess(frac, 0.38)

    def test_line_messages_refer_back(self):
        p = {"id": "t00002", "kind": "chat", "style": "plain", "sub": "thanks", "ctx": {"action": "talk"}}
        content = td.line_messages(p, earlier=["hello there", "good morning"], refer_back=True)[1]["content"]
        self.assertIn("hello there", content)
        self.assertIn("good morning", content)
        self.assertIn("Earlier in this visit the customer said:", content)
        self.assertIn("You may refer back", content)
        self.assertIn("do not have to", content)
        self.assertNotIn("Refer back", content)
        plain = td.line_messages(p)[1]["content"]
        self.assertNotIn("Earlier in this visit", plain)
        self.assertNotIn("You may refer back", plain)

    def _assemble_inputs(self, visits):
        """visits: list of (visit, [(line, say), ...]); turn 0 has no history, later turns carry earlier turns."""
        cases, prompts, replies, judged = {}, {}, {}, []
        for visit, turns in visits:
            history = []
            for turn, (line, say) in enumerate(turns):
                i = f"{visit}-{turn}"
                cases[i] = {"cat": "chat", "ctx": {"action": "talk"}, "player": line,
                            "visit": visit, "turn": turn}
                prompts[i] = {"system": "sys", "user": f"them: «{line}»",
                              "history": [dict(h) for h in history]}
                replies[i] = {"attempt": 0, "mood": "warm", "say": [say]}
                judged.append({"id": i, "attempt": 0, "ok": True})
                history.append({"d": f"them: «{line}»",
                                "reply": f"chat warm\n{say}\n-\n"})
        return cases, prompts, replies, judged

    def _run_assemble(self, visits, heldout=(), val_share=0.1, seed=1):
        with contextlib.redirect_stdout(io.StringIO()):
            return td.assemble(*self._assemble_inputs(visits), list(heldout),
                               val_share=val_share, seed=seed)

    def test_assemble_keeps_history_and_splits_by_visit(self):
        visits = [("v0", [("alpha bravo charlie delta", "Reply zero alpha bravo."),
                          ("echo foxtrot golf hotel", "Reply one echo foxtrot.")]),
                  ("v1", [("india juliett kilo lima", "Reply two india juliett."),
                          ("mike november oscar papa", "Reply three mike november.")]),
                  ("v2", [("quebec romeo sierra tango", "Reply four quebec romeo."),
                          ("uniform victor whiskey xray", "Reply five uniform victor.")])]
        train, val, world = self._run_assemble(visits, val_share=0.5)
        self.assertTrue(val)
        by_id = {e["id"]: e for e in train + val}
        self.assertEqual(by_id["v0-1"]["history"],
                         [{"d": "them: «alpha bravo charlie delta»",
                           "reply": "chat warm\nReply zero alpha bravo.\n-\n"}])
        self.assertEqual(by_id["v1-1"]["history"],
                         [{"d": "them: «india juliett kilo lima»",
                           "reply": "chat warm\nReply two india juliett.\n-\n"}])
        self.assertEqual(by_id["v0-0"]["history"], [])
        train_visits = {e["id"].split("-")[0] for e in train}
        val_visits = {e["id"].split("-")[0] for e in val}
        self.assertFalse(train_visits & val_visits)  # same visit never in both splits
        self.assertTrue(all(e["split"] == "train" for e in train))
        self.assertTrue(all(e["split"] == "val" for e in val))

    def test_assemble_drops_history_heldout_visit(self):
        visits = [("v0", [("alpha bravo charlie delta", "Reply zero alpha bravo."),
                          ("echo foxtrot golf hotel", "Reply one echo foxtrot.")]),
                  ("v1", [("india juliett kilo lima", "Reply two india juliett."),
                          ("mike november oscar papa", "Reply three mike november.")])]
        # a history turn near a held-out line drops the whole visit (both rows)
        train, val, world = self._run_assemble(visits, heldout=["alpha bravo charlie delta"])
        self.assertEqual({e["id"] for e in train + val}, {"v1-0", "v1-1"})
        # a turn>=1 case with no prompt history is dropped (earlier turns never accepted)
        cases, prompts, replies, judged = self._assemble_inputs(visits)
        prompts["v0-1"]["history"] = []
        with contextlib.redirect_stdout(io.StringIO()):
            train, val, world = td.assemble(cases, prompts, replies, judged, [])
        self.assertNotIn("v0-1", {e["id"] for e in train + val})
        self.assertIn("v0-0", {e["id"] for e in train + val})

    def test_apply_history(self):
        def ok(id_):
            return {"id": id_, "grammar_ok": True, "why": "", "tokens": 1, "shown": f"reply {id_}"}
        def prompt(id_):
            return {"id": id_, "user": f"user {id_}"}
        cases = [
            {"id": "a0", "visit": "v0", "turn": 0},
            {"id": "a1", "visit": "v0", "turn": 1},
            {"id": "a2", "visit": "v0", "turn": 2},
            {"id": "b0", "visit": "v1", "turn": 0},
            {"id": "b1", "visit": "v1", "turn": 1},
        ]
        prompts = {r["id"]: prompt(r["id"]) for r in cases}
        checked = {r["id"]: ok(r["id"]) for r in cases}
        new, changed = td.apply_history(cases, prompts, checked)
        by_id = {r["id"]: r for r in new}
        self.assertNotIn("history", by_id["a0"])
        self.assertEqual(by_id["a1"]["history"], [{"d": "user a0", "reply": "reply a0"}])
        self.assertEqual(by_id["a2"]["history"],
                         [{"d": "user a0", "reply": "reply a0"}, {"d": "user a1", "reply": "reply a1"}])
        self.assertEqual(by_id["b1"]["history"], [{"d": "user b0", "reply": "reply b0"}])
        self.assertEqual(set(changed), {"a1", "a2", "b1"})
        self.assertNotIn("history", cases[1])  # inputs unmutated
        # blocked when turn 1 not accepted
        checked2 = dict(checked)
        checked2["a1"] = dict(checked["a1"], grammar_ok=False)
        new2, changed2 = td.apply_history(cases, prompts, checked2)
        self.assertNotIn("history", {r["id"]: r for r in new2}["a2"])
        self.assertEqual({r["id"]: r for r in new2}["a1"]["history"], [{"d": "user a0", "reply": "reply a0"}])
        # filled once accepted, then idempotent
        new3, _ = td.apply_history(new2, prompts, checked)
        self.assertIn("history", {r["id"]: r for r in new3}["a2"])
        new4, changed4 = td.apply_history(new3, prompts, checked)
        self.assertEqual(changed4, [])
        self.assertEqual(new4, new3)

    def test_cmd_judge_stop_share_exit_repeats_on_rerun(self):
        with tempfile.TemporaryDirectory() as run:
            ctx = {"action": "talk"}
            td.write_jsonl(os.path.join(run, "cases.jsonl"),
                           [{"id": i, "cat": "chat", "ctx": ctx} for i in ("ok1", "no1", "no2")])
            td.write_jsonl(os.path.join(run, "prompts.jsonl"),
                           [{"id": i, "system": "s", "user": "decided: talk\nthem: hi"} for i in ("ok1", "no1", "no2")])
            td.write_jsonl(os.path.join(run, "replies.jsonl"),
                           [{"id": i, "attempt": 0, "mood": "warm", "say": ["Fine day."], "faults": []} for i in ("ok1", "no1", "no2")])
            td.write_jsonl(os.path.join(run, "checked.jsonl"),
                           [{"id": i, "attempt": 0, "grammar_ok": True, "why": "", "tokens": 1} for i in ("ok1", "no1", "no2")])
            stand = os.path.join(run, "stand.jsonl")
            td.write_jsonl(stand, [{"key": f"judge:{q}:ok1", "out": {q: True}} for q in ("decision", "opener", "sense")] + [{"key": "judge:decision:no1", "out": {"decision": False}}, {"key": "judge:decision:no2", "out": {"decision": True}}, {"key": "judge:opener:no2", "out": {"opener": True}}, {"key": "judge:sense:no2", "out": {"sense": False}}])
            for _ in range(2):  # first run and a rerun with nothing new: same exit
                with contextlib.redirect_stdout(io.StringIO()):
                    with self.assertRaises(SystemExit):
                        td.main(["judge", run, "--stand-in", stand])
            self.assertEqual(len(td.jsonl(os.path.join(run, "judge.jsonl"))), 3)

    def test_cmd_judge_world_row_world_ok_decides(self):
        with tempfile.TemporaryDirectory() as run:
            ctx = {"action": "talk"}
            td.write_jsonl(os.path.join(run, "cases.jsonl"),
                           [{"id": "badworld", "cat": "question", "world": True, "ctx": ctx},
                            {"id": "goodworld", "cat": "question", "world": True, "ctx": ctx}])
            td.write_jsonl(os.path.join(run, "prompts.jsonl"),
                           [{"id": i, "system": "s", "user": "decided: talk\nthem: hi"} for i in ("badworld", "goodworld")])
            td.write_jsonl(os.path.join(run, "replies.jsonl"),
                           [{"id": i, "attempt": 0, "mood": "warm", "say": ["Fine day."], "faults": []} for i in ("badworld", "goodworld")])
            td.write_jsonl(os.path.join(run, "checked.jsonl"),
                           [{"id": i, "attempt": 0, "grammar_ok": True, "why": "", "tokens": 1} for i in ("badworld", "goodworld")])
            stand = os.path.join(run, "stand.jsonl")
            td.write_jsonl(stand, [{"key": f"judge:{q}:badworld", "out": {q: True}} for q in ("decision", "opener", "sense")] + [{"key": "judge:world:badworld", "out": {"world_ok": False}}] + [{"key": f"judge:{q}:goodworld", "out": {q: True}} for q in ("decision", "opener", "sense")] + [{"key": "judge:world:goodworld", "out": {"world_ok": True}}])
            with contextlib.redirect_stdout(io.StringIO()):
                td.main(["judge", run, "--stand-in", stand, "--stop-share", "1"])
            rows = {r["id"]: r for r in td.jsonl(os.path.join(run, "judge.jsonl"))}
            self.assertEqual(rows["badworld"], {"id": "badworld", "attempt": 0, "ok": False, "decision": True, "opener": True, "sense": True, "world_ok": False})
            self.assertEqual(rows["goodworld"], {"id": "goodworld", "attempt": 0, "ok": True, "decision": True, "opener": True, "sense": True, "world_ok": True})

    def test_cmd_lines_copies_world_flag_into_case(self):
        with tempfile.TemporaryDirectory() as run:
            td.write_jsonl(os.path.join(run, "plan.jsonl"),
                           [{"id": "t00000", "kind": "question", "sub": "asks about this place",
                             "style": "plain", "world": True, "ctx": {"action": "talk", "tier": "neutral", "name": "Otto"}}])
            stand = os.path.join(run, "stand.jsonl")
            td.write_jsonl(stand, [{"key": "lines:t00000", "out": {"line": "zebra quarry friend"}}])
            with contextlib.redirect_stdout(io.StringIO()):
                td.main(["lines", run, "--stand-in", stand])
            cases = td.jsonl(os.path.join(run, "cases.jsonl"))
            self.assertEqual(len(cases), 1)
            self.assertEqual(cases[0]["id"], "t00000")
            self.assertIs(cases[0].get("world"), True)
            self.assertEqual(cases[0]["player"], "zebra quarry friend")

    def test_cmd_lines_keeps_visit_turn_and_world(self):
        with tempfile.TemporaryDirectory() as run:
            td.write_jsonl(os.path.join(run, "plan.jsonl"),
                           [{"id": "t00000", "kind": "question", "sub": "asks about this place",
                             "style": "plain", "world": True, "visit": "v0", "turn": 1,
                             "ctx": {"action": "talk", "tier": "neutral", "name": "Otto"}}])
            stand = os.path.join(run, "stand.jsonl")
            td.write_jsonl(stand, [{"key": "lines:t00000", "out": {"line": "zebra quarry friend"}}])
            with contextlib.redirect_stdout(io.StringIO()):
                td.main(["lines", run, "--stand-in", stand])
            cases = td.jsonl(os.path.join(run, "cases.jsonl"))
            self.assertEqual(len(cases), 1)
            self.assertEqual(cases[0]["visit"], "v0")
            self.assertEqual(cases[0]["turn"], 1)
            self.assertIs(cases[0].get("world"), True)

    def test_cmd_judge_world_row_in_a_visit_world_ok_decides(self):
        with tempfile.TemporaryDirectory() as run:
            ctx = {"action": "talk"}
            td.write_jsonl(os.path.join(run, "cases.jsonl"),
                           [{"id": "v0-0", "cat": "question", "world": True, "visit": "v0", "turn": 0, "ctx": ctx},
                            {"id": "v0-1", "cat": "question", "world": True, "visit": "v0", "turn": 1, "ctx": ctx}])
            td.write_jsonl(os.path.join(run, "prompts.jsonl"),
                           [{"id": i, "system": "s", "user": "decided: talk\nthem: hi"} for i in ("v0-0", "v0-1")])
            td.write_jsonl(os.path.join(run, "replies.jsonl"),
                           [{"id": i, "attempt": 0, "mood": "warm", "say": ["Fine day."], "faults": []} for i in ("v0-0", "v0-1")])
            td.write_jsonl(os.path.join(run, "checked.jsonl"),
                           [{"id": i, "attempt": 0, "grammar_ok": True, "why": "", "tokens": 1} for i in ("v0-0", "v0-1")])
            stand = os.path.join(run, "stand.jsonl")
            td.write_jsonl(stand, [{"key": f"judge:{q}:v0-0", "out": {q: True}} for q in ("decision", "opener", "sense")] + [{"key": "judge:world:v0-0", "out": {"world_ok": False}}] + [{"key": f"judge:{q}:v0-1", "out": {q: True}} for q in ("decision", "opener", "sense")] + [{"key": "judge:world:v0-1", "out": {"world_ok": True}}])
            with contextlib.redirect_stdout(io.StringIO()):
                td.main(["judge", run, "--stand-in", stand, "--stop-share", "1"])
            rows = {r["id"]: r for r in td.jsonl(os.path.join(run, "judge.jsonl"))}
            self.assertEqual(rows["v0-0"], {"id": "v0-0", "attempt": 0, "ok": False, "decision": True, "opener": True, "sense": True, "world_ok": False})
            self.assertEqual(rows["v0-1"], {"id": "v0-1", "attempt": 0, "ok": True, "decision": True, "opener": True, "sense": True, "world_ok": True})

    def test_assemble_keeps_world_row_in_a_visit(self):
        visits = [("v0", [("alpha bravo charlie delta", "Reply zero alpha bravo."),
                          ("echo foxtrot golf hotel", "Reply one echo foxtrot.")])]
        cases, prompts, replies, judged = self._assemble_inputs(visits)
        cases["v0-0"]["world"] = True
        cases["v0-1"]["world"] = True
        with contextlib.redirect_stdout(io.StringIO()):
            train, val, world = td.assemble(cases, prompts, replies, judged, [], val_share=0)
        self.assertEqual((train, val), ([], []))
        self.assertEqual({e["id"] for e in world}, {"v0-0", "v0-1"})
        self.assertEqual({e["id"]: e for e in world}["v0-1"]["history"],
                         [{"d": "them: «alpha bravo charlie delta»",
                           "reply": "chat warm\nReply zero alpha bravo.\n-\n"}])
        with contextlib.redirect_stdout(io.StringIO()):
            train, val, world = td.assemble(cases, prompts, replies, judged, [], val_share=0, with_world=True)
        self.assertEqual({e["id"] for e in train + val}, {"v0-0", "v0-1"})
        self.assertEqual(world, [])

    def _mixed_visit_inputs(self):
        visits = [("v0", [("alpha bravo charlie delta", "Reply zero alpha bravo."),
                          ("echo foxtrot golf hotel", "Reply one echo foxtrot."),
                          ("india juliett kilo lima", "Reply two india juliett.")])]
        cases, prompts, replies, judged = self._assemble_inputs(visits)
        cases["v0-1"]["world"] = True  # turn 1 is the world question; turn 2 carries it in history
        return cases, prompts, replies, judged

    def test_assemble_mixed_visit_holds_world_and_later_turns(self):
        cases, prompts, replies, judged = self._mixed_visit_inputs()
        with contextlib.redirect_stdout(io.StringIO()):
            train, val, world = td.assemble(cases, prompts, replies, judged, [], val_share=0)
        self.assertEqual({e["id"] for e in train + val}, {"v0-0"})
        self.assertEqual({e["id"] for e in world}, {"v0-1", "v0-2"})
        self.assertTrue(all(e["split"] == "world" for e in world))

    def test_assemble_mixed_visit_missing_earlier_turn_still_holds(self):
        cases, prompts, replies, judged = self._mixed_visit_inputs()
        # Turn 0 rejected: gone from cases, and turn 2's history holds only turn 1.
        del cases["v0-0"], prompts["v0-0"], replies["v0-0"]
        judged = [j for j in judged if j["id"] != "v0-0"]
        prompts["v0-2"]["history"] = prompts["v0-2"]["history"][1:]
        with contextlib.redirect_stdout(io.StringIO()):
            train, val, world = td.assemble(cases, prompts, replies, judged, [], val_share=0.1, seed=1)
        self.assertEqual({e["id"] for e in world}, {"v0-1", "v0-2"})
        self.assertEqual(train + val, [])

    def test_assemble_mixed_visit_with_world_keeps_one_split(self):
        cases, prompts, replies, judged = self._mixed_visit_inputs()
        with contextlib.redirect_stdout(io.StringIO()):
            train, val, world = td.assemble(cases, prompts, replies, judged, [], val_share=0, with_world=True)
        self.assertEqual({e["id"] for e in train}, {"v0-0", "v0-1", "v0-2"})
        self.assertEqual((val, world), ([], []))

    def test_assemble_held_rows_do_not_leak_into_train_val_histories(self):
        cases, prompts, replies, judged = self._mixed_visit_inputs()
        with contextlib.redirect_stdout(io.StringIO()):
            train, val, world = td.assemble(cases, prompts, replies, judged, [], val_share=0.5)
        held = {e["id"] for e in world}
        for e in train + val:
            for h in e["history"]:
                self.assertNotIn(h["d"], {prompts[i]["user"] for i in held})
                self.assertNotIn(h["reply"].split("\n")[1], {r["say"][0] for i, r in replies.items() if i in held})

    def test_assemble_no_world_rows_matches_visit_split(self):
        visits = [("v0", [("alpha bravo charlie delta", "Reply zero alpha bravo."),
                          ("echo foxtrot golf hotel", "Reply one echo foxtrot.")]),
                  ("v1", [("india juliett kilo lima", "Reply two india juliett."),
                          ("mike november oscar papa", "Reply three mike november.")])]
        with contextlib.redirect_stdout(io.StringIO()):
            train, val, world = td.assemble(*self._assemble_inputs(visits), [], val_share=0.5)
        self.assertEqual(world, [])
        self.assertEqual({e["id"] for e in train + val}, {"v0-0", "v0-1", "v1-0", "v1-1"})
        self.assertFalse({e["id"].split("-")[0] for e in train} & {e["id"].split("-")[0] for e in val})

    def test_apply_history_judge_dropped_earlier_reply(self):
        def ok(id_):
            return {"id": id_, "grammar_ok": True, "why": "", "tokens": 1, "shown": f"reply {id_}"}
        cases = [{"id": "a0", "visit": "v0", "turn": 0},
                 {"id": "a1", "visit": "v0", "turn": 1,
                  "history": [{"d": "user a0", "reply": "reply a0"}]}]
        prompts = {i: {"id": i, "user": f"user {i}"} for i in ("a0", "a1")}
        checked = {i: ok(i) for i in ("a0", "a1")}
        # judge's opener question dropped a0: a1 loses its history and is marked changed
        new, changed = td.apply_history(cases, prompts, checked, judged={"a0": {"ok": False, "decision": True, "opener": False}})
        self.assertNotIn("history", {r["id"]: r for r in new}["a1"])
        self.assertEqual(changed, ["a1"])
        new2, changed2 = td.apply_history(cases, prompts, checked, judged={"a0": {"ok": True, "decision": True, "opener": True, "sense": True}})
        self.assertEqual({r["id"]: r for r in new2}["a1"]["history"], [{"d": "user a0", "reply": "reply a0"}])
        self.assertEqual(changed2, [])

    def test_cmd_history_judge_dropped_earlier_reply_marks_later_changed(self):
        def ok(id_):
            return {"id": id_, "attempt": 0, "grammar_ok": True, "why": "", "tokens": 1, "shown": f"reply {id_}"}
        cases = [
            {"id": "a0", "visit": "v0", "turn": 0, "player": "hello", "ctx": {"action": "talk"}},
            {"id": "a1", "visit": "v0", "turn": 1, "player": "again", "ctx": {"action": "talk"},
             "history": [{"d": "user a0", "reply": "reply a0"}]},
        ]
        prompts = [{"id": i, "system": "sys", "user": f"user {i}", "history": []} for i in ("a0", "a1")]
        with tempfile.TemporaryDirectory() as run:
            td.write_jsonl(os.path.join(run, "cases.jsonl"), cases)
            td.write_jsonl(os.path.join(run, "prompts.jsonl"), prompts)
            td.write_jsonl(os.path.join(run, "checked.jsonl"), [ok("a0"), ok("a1")])
            td.write_jsonl(os.path.join(run, "replies.jsonl"),
                           [{"id": i, "attempt": 0, "faults": [], "say": ["Fine day."]} for i in ("a0", "a1")])
            td.write_jsonl(os.path.join(run, "judge.jsonl"),
                           [{"id": "a0", "attempt": 0, "ok": False, "decision": True, "opener": False},
                            {"id": "a1", "attempt": 0, "ok": True, "decision": True, "opener": True, "sense": True}])
            real_build, real_decide = td.build, td.game_decide
            td.build = lambda a, changed, run_, name: [{"id": c["id"], "system": "sys",
                                                        "user": f"user {c['id']}", "history": []} for c in changed]
            td.game_decide = lambda a, cases: ({}, {"direct": 0, "offer": 0})
            try:
                quiet("history", run, "--tests", "unused")
            finally:
                td.build, td.game_decide = real_build, real_decide
            by_id = {c["id"]: c for c in td.jsonl(os.path.join(run, "cases.jsonl"))}
            self.assertNotIn("history", by_id["a1"])  # a0's reply was judge-dropped: a1 keeps no history
            self.assertEqual({r["id"] for r in td.jsonl(os.path.join(run, "judge.jsonl"))}, {"a0"})  # a1's judge row is stale
            self.assertEqual({r["id"]: r["history"] for r in td.jsonl(os.path.join(run, "prompts.jsonl"))}["a1"], [])


    def _goods_run(self, run):
        ctx = {"action": "talk", "sells": ["rope", "egg"], "buys": []}
        ids = [("v0-0", "v0", 0), ("v0-1", "v0", 1), ("v1-0", "v1", 0), ("v1-1", "v1", 1), ("b0", "b0", 0)]
        td.write_jsonl(os.path.join(run, "plan.jsonl"),
                       [{"id": i, "kind": "chat", "visit": v, "turn": t, "ctx": ctx} for i, v, t in ids])
        players = {"v0-0": "alpha bravo", "v0-1": "echo foxtrot", "v1-0": "india juliett",
                   "v1-1": "mike november", "b0": "oscar papa"}
        td.write_jsonl(os.path.join(run, "cases.jsonl"),
                       [{"id": i, "cat": "chat", "ctx": ctx, "player": players[i], "visit": v, "turn": t}
                        for i, v, t in ids])
        users = {"v0-0": "decided: talk\nthem: «alpha bravo»", "v0-1": "decided: talk\nthem: «echo foxtrot»",
                 "v1-0": "decided: talk\nthem: «india juliett»", "v1-1": "decided: talk\nthem: «mike november»",
                 "b0": "decided: talk\nthem: «oscar papa»"}
        prompts = [{"id": "v0-0", "system": "sys", "user": users["v0-0"], "history": []},
                   {"id": "v0-1", "system": "sys", "user": users["v0-1"],
                    "history": [{"d": users["v0-0"], "reply": "warm\nRope too, friend.\n-\n"}]},
                   {"id": "v1-0", "system": "sys", "user": users["v1-0"], "history": []},
                   {"id": "v1-1", "system": "sys", "user": users["v1-1"], "history": []},
                   {"id": "b0", "system": "sys", "user": users["b0"], "history": []}]
        td.write_jsonl(os.path.join(run, "prompts.jsonl"), prompts)
        says = {"v0-0": "Rope too, friend.", "v0-1": "A fine day, friend.", "v1-0": "Morning, friend.",
                "v1-1": "A good day, friend.", "b0": "Good day, friend."}
        td.write_jsonl(os.path.join(run, "replies.jsonl"),
                       [{"id": i, "attempt": 0, "mood": "warm", "say": [says[i]], "faults": []} for i, _, _ in ids])
        td.write_jsonl(os.path.join(run, "checked.jsonl"),
                       [{"id": i, "attempt": 0, "grammar_ok": True, "why": "", "tokens": 1} for i, _, _ in ids])
        td.write_jsonl(os.path.join(run, "judge.jsonl"),
                       [{"id": i, "attempt": 0, "ok": True} for i, _, _ in ids])
        td.write_jsonl(os.path.join(run, "rejected.jsonl"),
                       [{"stage": "line", "id": "v0-0", "attempt": 0, "reason": "near another line"}])
        td.write_jsonl(os.path.join(run, "heldout.jsonl"), [{"player": "india juliett"}])

    def test_assemble_flagged_report_only(self):
        with tempfile.TemporaryDirectory() as run:
            self._goods_run(run)
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                td.main(["assemble", run, "--heldout", os.path.join(run, "heldout.jsonl")])
            out = buf.getvalue()
            kept = {r["id"] for n in ("train.jsonl", "val.jsonl") for r in td.jsonl(os.path.join(run, n))}
            self.assertEqual(kept, {"v0-0", "v0-1", "b0"})
            self.assertEqual(td.jsonl(os.path.join(run, "flagged_goods.jsonl")),
                             [{"id": "v0-0", "kind": "chat", "word": "rope", "clause": "Rope too, friend.",
                               "prompt_lines": ["decided: talk", "them: «alpha bravo»"]}])
            self.assertIn("flagged for unshown goods: chat=1", out)
            self.assertNotIn("held for unshown goods", out)
            lines = td.trial_report(run)
            self.assertIn("chat\tfirst\t3\t2\t0\t1\t1\t0\t0", lines)
            self.assertIn("chat\tlater\t2\t1\t0\t0\t0\t0\t1", lines)
            self.assertIn("v0-0\tchat\trope\tRope too, friend.\tdecided: talk | them: «alpha bravo»", lines)

    def test_goods_report_reads_only(self):
        with tempfile.TemporaryDirectory() as run:
            path = os.path.join(run, "rows.jsonl")
            td.write_jsonl(path, [
                {"id": "a", "d": "decided: talk\nthem: «hi»", "history": [],
                 "parsed": {"say": ["Eggs here."]}, "meta": {"intent": "chat"}},
                {"id": "b", "d": "decided: talk\nthem: «hi»", "history": [],
                 "parsed": {"say": ["Fine day."]}, "meta": {"intent": "chat"}}])
            before = open(path, encoding="utf-8").read()
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                td.main(["goods-report", path])
            self.assertEqual(buf.getvalue().splitlines(),
                             ["a\tchat\tegg\tEggs here.\tdecided: talk | them: «hi»",
                              "flagged chat: 1/2", "flagged all: 1/2"])
            self.assertEqual(open(path, encoding="utf-8").read(), before)
            self.assertEqual(os.listdir(run), ["rows.jsonl"])


TraderTalkData = Data  # name the harness selects by


if __name__ == "__main__":
    unittest.main()
