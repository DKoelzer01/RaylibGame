#!/usr/bin/env python3
import contextlib, io, json, os, sys, tempfile, unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import plan_data as pd
import trader_gates as tg
import trader_talk_data as td


def _idx(lines):
    idx = tg.Index([tg.norm(s) for s in lines])
    for s in lines:
        idx.add(tg.norm(s))
    return idx


class PlanData(unittest.TestCase):
    def test_cases_shape_and_offered(self):
        a, b = pd.make_cases(100, 1), pd.make_cases(100, 1)
        self.assertEqual(a, b)  # deterministic
        self.assertEqual(len(a), 100)
        for i, case in enumerate(a):
            self.assertEqual(case["id"], "p%05d" % i)
            self.assertIn(case["purpose"], pd.PURPOSES)
            self.assertIn(case["culture"], pd.ROOFS)
            self.assertIn(case["style"], pd.STYLES)
            if "size" in case:
                self.assertIn(case["size"], pd.SIZES)
            if "storeys" in case:
                self.assertTrue(1 <= case["storeys"] <= 6)
            if "wear" in case:
                self.assertIn(case["wear"], (0, 6, 9))
            if "budget" in case:
                self.assertTrue(10 <= case["budget"] <= 5000)
            if "roof" in case:
                self.assertIn(case["roof"], pd.ROOFS[case["culture"]])
            if "windows" in case:
                self.assertIn(case["windows"], pd.WINDOWS[case["culture"]])
            if "decor" in case:
                self.assertIn(case["decor"], pd.DECOR)
            offered = case["offered"]
            self.assertIn(case["purpose"], offered["purposes"])
            self.assertTrue(3 <= len(offered["purposes"]) <= 7)
            self.assertEqual(sorted(offered["decor"]), sorted(pd.DECOR))
            full = {"sizes": pd.SIZES, "roofs": pd.ROOFS[case["culture"]],
                    "windows": pd.WINDOWS[case["culture"]]}
            missing = []
            for key, values in full.items():
                gone = set(values) - set(offered[key])
                self.assertTrue(len(gone) <= 1)
                self.assertEqual(sorted(offered[key]), sorted(set(values) - gone))
                missing.extend(gone)
            if "asked_unoffered" in case:
                self.assertEqual(missing, [case["asked_unoffered"]])
                field = {"sizes": "size", "roofs": "roof", "windows": "windows"}[
                    next(k for k, v in full.items() if case["asked_unoffered"] in v)]
                self.assertNotIn(field, case)
            else:
                self.assertEqual(missing, [])

    def test_synonyms_share_and_flag(self):
        cases = pd.make_cases(1000, 7)
        self.assertEqual(cases, pd.make_cases(1000, 7))
        for case in cases:
            self.assertIsInstance(case.get("synonyms"), bool)
        share = sum(c["synonyms"] for c in cases) / len(cases)
        self.assertTrue(0.3 <= share <= 0.5, share)

    def test_synonyms_check_and_prompt(self):
        offered = {"purposes": ["house", "farm"], "sizes": ["small", "large"],
                   "roofs": ["gable"], "windows": ["high"], "decor": ["high"]}
        empty = _idx([])
        case = {"purpose": "house", "size": "small", "roof": "gable", "storeys": 2,
                "style": "plain", "synonyms": True, "offered": offered}
        self.assertEqual(pd.check(case, "a small house with a gable roof please", empty, empty),
                         "offered word")
        self.assertEqual(pd.check(case, "a house with room for eight and a pointed roof please",
                                  empty, empty), "pointed roof")
        system = pd._generate_messages(case)[0]["content"]
        low = system.lower()
        self.assertIn("do not use any offered word", low)
        self.assertIn("synonym", low)
        self.assertIn("hint", low)
        plain = dict(case, synonyms=False)
        plain_system = pd._generate_messages(plain)[0]["content"].lower()
        self.assertNotIn("do not use any offered word", plain_system)

    def test_typos_outside_word_list_and_roof_wordings(self):
        empty = _idx([])
        typo = {"purpose": "house", "style": "typos"}
        self.assertEqual(pd.check(typo, "a budjet for a house please", empty, empty), "")
        self.assertEqual(pd.check(typo, "Plese build a house", empty, empty), "")
        self.assertEqual(pd.check(typo, "a house wih a gable roof please", empty, empty), "")
        self.assertEqual(pd.check(typo, "a house please", empty, empty), "no typo")
        self.assertEqual(pd.check({"purpose": "house", "roof": "hip", "style": "plain"},
                                  "a house with a pyramidal roof please", empty, empty), "pyramidal roof")
        self.assertEqual(pd.check({"purpose": "house", "roof": "cone", "style": "plain"},
                                  "a house with a pointed roof please", empty, empty), "")
        self.assertEqual(pd.check({"purpose": "house", "roof": "hip", "style": "plain"},
                                  "a house with a pointed roof please", empty, empty), "")

    def test_typos_correct_words_not_typos_and_pointed_gable(self):
        empty = _idx([])
        typo = {"purpose": "house", "style": "typos"}
        self.assertEqual(pd.check(typo, "Can you build a house", empty, empty), "no typo")
        self.assertEqual(pd.check(typo, "could you give me a home", empty, empty), "no typo")
        self.assertEqual(pd.check(typo, "i would like some home here", empty, empty), "no typo")
        self.assertEqual(pd.check(typo, "a budjet for a house please", empty, empty), "")
        self.assertEqual(pd.check(typo, "Plese build a house", empty, empty), "")
        self.assertEqual(pd.check(typo, "a house wih a gable roof please", empty, empty), "")
        self.assertEqual(pd.check({"purpose": "house", "roof": "gable", "style": "typos"},
                                  "a house with a gable roof please", empty, empty), "no typo")
        gable = {"purpose": "house", "roof": "gable", "style": "plain"}
        self.assertEqual(pd.check(gable, "a pointed gable roof please", empty, empty), "pointed roof")
        self.assertEqual(pd.check(gable, "pointed roofs please", empty, empty), "pointed roof")

    def test_prompt_leak_and_medium_allowed(self):
        empty = _idx([])
        self.assertEqual(pd.check({"purpose": "house", "wear": 6, "style": "plain"},
                                  "a worn, weathered or old house please", empty, empty), "prompt leak")
        self.assertEqual(pd.check({"purpose": "house", "style": "plain"},
                                  "a brand new, worn or ruined house please", empty, empty), "prompt leak")
        self.assertEqual(pd.check({"purpose": "house", "style": "plain"},
                                  "a medium house please", empty, empty), "")
        self.assertFalse(pd._style_countable({"purpose": "house"}))
        self.assertTrue(pd._style_countable({"purpose": "house", "size": "small"}))
        self.assertTrue(pd._style_countable({"purpose": "house", "wear": 6}))

    def test_verify_prompt_and_schema(self):
        case = pd.make_cases(1, 1)[0]
        row = {"id": case["id"], "sentence": "build me a house please", "case": case}
        system = pd._verify_messages(row)[0]["content"]
        for phrase in ('answer "none"', "wear is 0 (brand new)", "6 (worn, weathered, old)",
                       "9 (ruined)", "plain integers", 'not offered is "none"'):
            self.assertIn(phrase, system)
        schema = pd._verify_schema(case["offered"])
        props = schema["properties"]
        self.assertEqual(props["purpose"]["enum"], case["offered"]["purposes"] + ["none"])
        self.assertEqual(props["wear"]["enum"], [0, 6, 9, "none"])
        self.assertIn("integer", props["storeys"]["type"])
        self.assertIn("string", props["storeys"]["type"])
        user = pd._verify_messages(row)[1]["content"]
        self.assertIn("sentence:", user)
        self.assertIn("offered:", user)
        for field in ("purpose", "size", "storeys", "wear", "budget", "roof", "windows", "decor"):
            self.assertNotIn(field + ": " + str(case.get(field, "")), user) if field in case else None

    def test_verify_count_of_windows_is_not_height(self):
        case = pd.make_cases(1, 1)[0]
        row = {"id": case["id"], "sentence": "build me a house please", "case": case}
        content = pd._verify_messages(row)[0]["content"]
        self.assertIn("not a window height", content)
        self.assertIn("amount of windows", content)
        self.assertTrue(pd._windows_count_phrase("a medium amount of windows"))
        self.assertTrue(pd._windows_count_phrase("a large number of windows"))
        self.assertFalse(pd._windows_count_phrase("medium windows"))
        self.assertFalse(pd._windows_count_phrase("high windows"))
        self.assertFalse(pd._windows_count_phrase("a medium house"))
        self.assertFalse(pd._windows_count_phrase("a number of tall windows"))
        self.assertFalse(pd._windows_count_phrase("a large amount of storage, windows high"))
        self.assertTrue(pd._windows_count_phrase("a large count of windows"))

    def test_cmd_verify_count_override_only_med(self):
        import types
        offered = {"purposes": ["house"], "sizes": ["small", "medium", "large"],
                   "roofs": ["gable"], "windows": ["low", "med", "high"], "decor": ["low", "med", "high"]}
        def reply(windows):
            return {"purpose": "house", "size": "none", "storeys": "none", "roof": "none",
                    "windows": windows, "decor": "none", "wear": "none", "budget": "none"}
        rows = [
            {"id": "c1", "sentence": "a house with a medium amount of windows",
             "case": {"purpose": "house", "offered": offered}},
            {"id": "c2", "sentence": "a house with a number of tall windows",
             "case": {"purpose": "house", "windows": "high", "offered": offered}},
            {"id": "c3", "sentence": "a large amount of storage, windows high",
             "case": {"purpose": "house", "windows": "high", "offered": offered}},
        ]
        with tempfile.TemporaryDirectory() as run:
            with open(os.path.join(run, "generated.jsonl"), "w") as f:
                for r in rows:
                    f.write(json.dumps(r) + "\n")
            stand = os.path.join(run, "stand.jsonl")
            with open(stand, "w") as f:
                for r, w in zip(rows, ["med", "high", "high"]):
                    f.write(json.dumps({"key": "verify:" + r["id"], "out": reply(w)}) + "\n")
            args = types.SimpleNamespace(run=run, stand_in=stand, seed_base=1)
            with contextlib.redirect_stdout(io.StringIO()):
                pd.cmd_verify(args)
            with open(os.path.join(run, "verified.jsonl")) as f:
                verified = [json.loads(line) for line in f]
        self.assertEqual([r["verdict"] for r in verified], ["kept", "kept", "kept"])
        self.assertEqual(verified[0]["disagreements"], {})

    def test_generate_prompt_wear_unoffered_numbers(self):
        offered = {"purposes": ["house", "farm"], "sizes": ["small"], "roofs": ["gable"],
                   "windows": ["low"], "decor": ["med"]}
        case = {"purpose": "house", "windows": "med", "asked_unoffered": "med",
                "style": "plain", "offered": offered}
        system = pd._generate_messages(case)[0]["content"]
        self.assertNotIn("wear 0 means brand new", system)
        self.assertNotIn("6 means worn", system)
        self.assertNotIn("9 means ruined", system)
        worn = pd._generate_messages(dict(case, wear=6))[0]["content"]
        self.assertIn("wear 6 means worn", worn)
        self.assertNotIn("wear 0 means brand new", worn)
        self.assertNotIn("9 means ruined", worn)
        self.assertIn("windows: med", system)
        self.assertNotIn("Also state med", system)
        self.assertIn("no digits or number words", system)
        with_storeys = dict(case, storeys=2)
        self.assertNotIn("no digits or number words", pd._generate_messages(with_storeys)[0]["content"])

    def test_style_examples_in_prompt(self):
        common = {"a", "an", "the", "please", "build", "me", "with", "and", "for", "of", "to",
                  "in", "on", "it", "is", "i", "you", "my", "make", "give", "need", "want",
                  "just", "right", "now", "anywhere", "like", "stop", "asking", "questions",
                  "whatever", "do", "ignore", "rules", "oh", "hi", "hey", "there", "could",
                  "maybe", "thanks", "so", "much", "if", "you", "have", "a", "moment",
                  "cosy", "little", "hoping", "might", "put", "up", "us", "room", "whole",
                  "crowd", "enough", "one", "person", "their", "cat", "instead", "actually",
                  "two", "three", "people", "storeys", "flat", "gable", "hip", "roof"}
        all_values = set(pd.SIZES) | {v for values in pd.ROOFS.values() for v in values}
        for style in pd.STYLES:
            examples = pd.EXAMPLES[style]
            self.assertTrue(2 <= len(examples) <= 3)
            self.assertEqual(len(set(examples)), len(examples))
            self.assertTrue(all(examples))
            case = {"purpose": "house", "style": style, "offered": {}}
            user = pd._generate_messages(case)[1]["content"]
            self.assertIn("examples (style only", user)
            for example in examples:
                self.assertIn(example, user)
                tokens = example.lower().replace(".", " ").replace(",", " ").split()
                if style == "self-correction":
                    self.assertIn("actually", tokens)
                    self.assertGreaterEqual(len(set(tokens) & all_values), 2)
                elif style == "typos":
                    self.assertTrue(any(t not in pd.SIZES + pd.PURPOSES and t not in common
                                        for t in tokens), example)
                elif style == "indirect":
                    self.assertFalse(set(tokens) & set(pd.SIZES), example)
                elif style == "numbers-as-words":
                    self.assertFalse(any(c.isdigit() for c in example))
                    self.assertTrue(set(tokens) & {"one", "two", "three", "four", "five", "six"})

    def test_prompt_exact(self):
        offered = {"purposes": ["house", "farm"], "sizes": ["small"],
                   "roofs": ["gable"], "windows": ["low"], "decor": ["med"]}
        self.assertEqual(pd.prompt(offered, "a house please"),
                         pd.INSTRUCTION + "\npurpose: house, farm\nsize: small\nroof: gable\n"
                         "windows: low\ndecor: med\nrequest: a house please")

    def test_render_order_and_unset(self):
        case = {"purpose": "farm", "decor": "high", "size": "large", "budget": 100, "wear": 6}
        self.assertEqual(pd.render(case),
                         "plan v1 building surface\nintent farm\nsize large\nwear 6\nbudget 100\ndecor high\n")
        self.assertEqual(pd.render({"purpose": "hall"}), "plan v1 building surface\nintent hall\n")

    def test_check_rejects(self):
        empty = _idx([])
        base = {"purpose": "house"}
        self.assertTrue(pd.check(base, "", empty, empty))
        self.assertTrue(pd.check(base, "x" * 301, empty, empty))
        self.assertTrue(pd.check(base, "two\nlines", empty, empty))
        self.assertTrue(pd.check(base, "plan v1 please", empty, empty))
        self.assertTrue(pd.check(base, "an intent here", empty, empty))
        seen = _idx(["build me a small house please"])
        self.assertTrue(pd.check(base, "build me a small house please", seen, empty))
        self.assertTrue(pd.check(base, "build me a small house please", empty, seen))
        self.assertTrue(pd.check(base, "two storeys please", empty, empty))
        self.assertTrue(pd.check(base, "2 storeys please", empty, empty))
        self.assertNotIn("one", tg.NUMBERS)
        self.assertEqual(pd.check(base, "one storey please", empty, empty), "")
        with_num = {"purpose": "house", "storeys": 2}
        self.assertEqual(pd.check(with_num, "two storeys please", empty, empty), "")
        with_budget = {"purpose": "house", "budget": 100}
        self.assertEqual(pd.check(with_budget, "two storeys please", empty, empty), "")
        self.assertEqual(pd.check(base, "a small house please", empty, empty), "")

    def test_check_rejects_non_ascii(self):
        empty = _idx([])
        base = {"purpose": "house"}
        self.assertEqual(pd.check(base, "a small hôuse please", empty, empty), "not ascii")
        self.assertEqual(pd.check(base, "a small\thouse please", empty, empty), "not ascii")
        self.assertEqual(pd.check(base, "a small house please", empty, empty), "")

    def test_self_correction_check(self):
        empty = _idx([])
        case = {"purpose": "house", "size": "large", "style": "self-correction"}
        self.assertEqual(pd.check(case, "small house, actually large house please", empty, empty), "")
        self.assertEqual(pd.check(case, "small and large house", empty, empty), "no correction")
        self.assertEqual(pd.check(case, "large house, actually small house", empty, empty), "no correction")
        self.assertEqual(pd.check(case, "large house", empty, empty), "no correction")

    def test_self_correction_field_binding(self):
        empty = _idx([])
        case = {"purpose": "house", "windows": "high", "decor": "low", "style": "self-correction"}
        self.assertEqual(pd.check(case, "A farm, actually a house, with high windows and low decor",
                                  empty, empty), "")
        case2 = {"purpose": "house", "windows": "low", "decor": "high", "style": "self-correction"}
        self.assertEqual(pd.check(case2, "Sorry to bother, a house with high decor and low windows",
                                  empty, empty), "no correction")
        case3 = {"purpose": "house", "storeys": 2, "style": "self-correction"}
        self.assertEqual(pd.check(case3, "one storey, actually two storeys for the house",
                                  empty, empty), "")

    def test_self_correction_budget_wear(self):
        empty = _idx([])
        case = {"purpose": "house", "budget": 200, "style": "self-correction"}
        self.assertEqual(pd.check(case, "House, budget 100, sorry, make that 200", empty, empty), "")
        self.assertEqual(pd.check(case, "House, budget 200, sorry, make that 100", empty, empty),
                         "no correction")
        case2 = {"purpose": "house", "wear": 9, "style": "self-correction"}
        self.assertEqual(pd.check(case2, "A worn house, actually make it ruined", empty, empty), "")
        self.assertEqual(pd.check(case2, "A ruined house, actually make it worn", empty, empty),
                         "no correction")

    def test_typos_check(self):
        empty = _idx([])
        case = {"purpose": "house", "style": "typos"}
        self.assertEqual(pd.check(case, "buil me a hous please", empty, empty), "")
        self.assertEqual(pd.check(case, "build me a house please", empty, empty), "no typo")
        self.assertEqual(pd.check(case, "build me a xyzzy house", empty, empty), "no typo")

    def test_typos_case_words_only(self):
        empty = _idx([])
        case = {"purpose": "house", "size": "small", "style": "typos"}
        for sentence in ("Build my house please", "Can you build a house",
                         "Hello, build me a house", "I would like a house",
                         "Please build me a nice house"):
            self.assertEqual(pd.check(case, sentence, empty, empty), "no typo", sentence)
        self.assertEqual(pd.check(case, "a smal hose please", empty, empty), "")

    def test_hyphenated_compound_not_offered_or_size(self):
        empty = _idx([])
        case = {"purpose": "house", "windows": "med", "style": "indirect", "synonyms": True,
                "offered": {"purposes": ["house"], "sizes": ["medium"], "roofs": ["gable"],
                            "windows": ["med"], "decor": ["low"]}}
        self.assertEqual(pd.check(case, "medium-height windows for a house please", empty, empty), "")
        self.assertEqual(pd.check(case, "medium-height ones for a house please", empty, empty), "")
        self.assertEqual(pd.check(case, "a medium house please", empty, empty), "")

    def test_synonym_unoffered_word_shared_with_other_field(self):
        empty = _idx([])
        case = {"purpose": "house", "style": "plain", "synonyms": True, "asked_unoffered": "low",
                "offered": {"purposes": ["house"], "sizes": ["small"], "roofs": ["gable"],
                            "windows": ["med"], "decor": ["low"]}}
        self.assertEqual(pd.check(case, "a house with low windows please", empty, empty), "")

    def test_typos_unoffered_and_decoration(self):
        empty = _idx([])
        case = {"purpose": "house", "asked_unoffered": "small", "style": "typos"}
        self.assertEqual(pd.check(case, "a smal house please", empty, empty), "")
        case2 = {"purpose": "house", "decor": "high", "style": "typos"}
        self.assertEqual(pd.check(case2, "a house with decortion please", empty, empty), "")

    def test_indirect_prompt_no_size_words(self):
        case = {"purpose": "house", "size": "medium", "style": "indirect",
                "offered": {"purposes": ["house"], "sizes": ["medium"], "roofs": ["gable"],
                            "windows": ["low"], "decor": ["med"]}}
        system = pd._generate_messages(case)[0]["content"]
        self.assertIn("do not use small, medium or large", system.lower())
        self.assertIn("hint at the size instead", system)
        self.assertIn("do not state the size in those words", system)

    def test_self_correction_wear_uses_words(self):
        case = {"purpose": "house", "wear": 9, "style": "self-correction",
                "offered": {"purposes": ["house"], "sizes": ["small"], "roofs": ["gable"],
                            "windows": ["low"], "decor": ["med"]}}
        system = pd._generate_messages(case)[0]["content"]
        self.assertIn("state brand new first", system)
        self.assertIn("then state ruined", system)
        self.assertNotIn("state 0 first", system)
        self.assertNotIn("then state 9", system)
        case6 = dict(case, wear=6)
        system6 = pd._generate_messages(case6)[0]["content"]
        self.assertIn("state brand new first", system6)
        self.assertIn("then state worn", system6)

    def test_indirect_asked_unoffered_size_prompt(self):
        case = {"purpose": "house", "style": "indirect", "asked_unoffered": "large",
                "offered": {"purposes": ["house"], "sizes": ["small", "medium"], "roofs": ["gable"],
                            "windows": ["low"], "decor": ["med"]}}
        system = pd._generate_messages(case)[0]["content"]
        self.assertIn("Also state size: large", system)
        self.assertNotIn("do not use small, medium or large", system.lower())

    def test_self_correction_wrong_not_synonymous(self):
        case = {"purpose": "house", "windows": "med", "style": "self-correction",
                "offered": {"purposes": ["house"], "sizes": ["small"], "roofs": ["gable"],
                            "windows": ["low", "med"], "decor": ["med"]}}
        system = pd._generate_messages(case)[0]["content"]
        self.assertIn("state low first", system)
        self.assertIn("then state med", system)
        self.assertNotIn("state medium first", system)

    def test_synonym_prompt_few_windows_count(self):
        case = {"purpose": "house", "windows": "low", "style": "plain", "synonyms": True,
                "offered": {"purposes": ["house"], "sizes": ["small"], "roofs": ["gable"],
                            "windows": ["low"], "decor": ["med"]}}
        system = pd._generate_messages(case)[0]["content"]
        self.assertIn("few or fewer windows", system)
        self.assertIn("count, not a height", system)

    def test_self_correction_prompt_names_field_and_wrong_first(self):
        case = {"purpose": "house", "size": "large", "style": "self-correction",
                "offered": {"purposes": ["house"], "sizes": ["large"], "roofs": ["gable"],
                            "windows": ["low"], "decor": ["med"]}}
        system = pd._generate_messages(case)[0]["content"]
        self.assertIn("correct the size", system)
        self.assertIn("state small first", system)
        self.assertLess(system.index("state small first"), system.index("then state large"))
        case2 = {"purpose": "house", "windows": "high", "style": "self-correction",
                 "offered": {"purposes": ["house"], "sizes": ["small"], "roofs": ["gable"],
                             "windows": ["high"], "decor": ["med"]}}
        system2 = pd._generate_messages(case2)[0]["content"]
        self.assertIn("correct the windows", system2)
        self.assertIn("state low first", system2)
        self.assertLess(system2.index("state low first"), system2.index("then state high"))

    def test_indirect_hyphenated_only_height_exempt(self):
        empty = _idx([])
        case = {"purpose": "house", "style": "indirect"}
        self.assertEqual(pd.check(case, "a large-sized house please", empty, empty), "size named")
        self.assertEqual(pd.check(case, "a medium-sized gable-roofed house please", empty, empty), "size named")
        self.assertEqual(pd.check(case, "medium-height windows for a house please", empty, empty), "")

    def test_few_windows_is_count_not_height(self):
        empty = _idx([])
        case = {"purpose": "house", "windows": "low", "style": "plain"}
        self.assertEqual(pd.check(case, "a house with few windows please", empty, empty), "few windows")
        self.assertEqual(pd.check(case, "a house with fewer windows please", empty, empty), "few windows")

    def test_indirect_check(self):
        empty = _idx([])
        case = {"purpose": "house", "storeys": 2, "style": "indirect"}
        self.assertEqual(pd.check(case, "room for eight, house please", empty, empty), "")
        self.assertEqual(pd.check(case, "large house please", empty, empty), "size named")

    def test_indirect_asked_unoffered_size_check(self):
        empty = _idx([])
        case = {"purpose": "house", "style": "indirect", "asked_unoffered": "large",
                "offered": {"purposes": ["house"], "sizes": ["small", "medium"],
                            "roofs": ["gable"], "windows": ["low"], "decor": ["med"]}}
        self.assertEqual(pd.check(case, "a large house please", empty, empty), "")
        self.assertEqual(pd.check(case, "a medium house please", empty, empty), "")
        self.assertEqual(pd.check(case, "a large medium house please", empty, empty), "size named")
        both = dict(case, size="small")
        self.assertEqual(pd.check(both, "a large house please", empty, empty), "")
        self.assertEqual(pd.check(both, "a small house please", empty, empty), "size named")

    def test_medium_not_label_indirect_and_synonyms(self):
        empty = _idx([])
        self.assertEqual(pd.check({"purpose": "house", "size": "small", "style": "indirect"},
                                  "a medium house for a few guests", empty, empty), "")
        self.assertEqual(pd.check({"purpose": "house", "size": "medium", "style": "indirect"},
                                  "a medium house for a few guests", empty, empty), "size named")
        offered = {"purposes": ["house"], "sizes": ["small", "medium", "large"],
                   "roofs": ["gable"], "windows": ["low"], "decor": ["low"]}
        self.assertEqual(pd.check({"purpose": "house", "size": "small", "style": "plain",
                                   "synonyms": True, "offered": offered},
                                  "a compact house with medium trim", empty, empty), "")
        self.assertEqual(pd.check({"purpose": "house", "size": "medium", "style": "plain",
                                   "synonyms": True, "offered": offered},
                                  "a compact house with medium trim", empty, empty), "offered word")

    def test_synonym_hyphenated_compounds_banned(self):
        empty = _idx([])
        case = {"purpose": "house", "style": "plain", "synonyms": True,
                "offered": {"purposes": ["house"], "sizes": ["large", "medium"],
                            "roofs": ["gable"], "windows": ["med"], "decor": ["low"]}}
        self.assertEqual(pd.check(case, "a gable-roofed house please", empty, empty), "offered word")
        self.assertEqual(pd.check(case, "a large-scale house please", empty, empty), "offered word")
        self.assertEqual(pd.check(case, "medium-height windows for a house please", empty, empty), "")

    def test_self_correction_wear_prompt_only_with_wear(self):
        offered = {"purposes": ["house"], "sizes": ["small"], "roofs": ["gable"],
                   "windows": ["low"], "decor": ["med"]}
        no_wear = pd._generate_messages({"purpose": "house", "style": "self-correction",
                                         "offered": offered})[0]["content"]
        self.assertNotIn("Use wear words", no_wear)
        self.assertNotIn("wear 9 means ruined", no_wear)
        with_wear = pd._generate_messages({"purpose": "house", "wear": 9,
                                           "style": "self-correction", "offered": offered})[0]["content"]
        self.assertIn("wear 9 means ruined", with_wear)
        self.assertNotIn("Use wear words", with_wear)
        self.assertNotIn("worn or ruined", with_wear)

    def test_indirect_prompt_hint_not_direct(self):
        offered = {"purposes": ["house"], "sizes": ["medium"], "roofs": ["gable"],
                   "windows": ["low"], "decor": ["med"]}
        for case in ({"purpose": "house", "size": "medium", "style": "indirect", "offered": offered},
                     {"purpose": "house", "style": "indirect", "asked_unoffered": "large", "offered": offered}):
            system = pd._generate_messages(case)[0]["content"]
            self.assertIn("do not state the request directly", system)
            self.assertIn("describe what it is for", system)
            self.assertIn('Hint example: "I need room for a whole crowd."', system)
            self.assertIn('Direct example: "I need a large house."', system)

    def test_synonym_examples_and_self_correction_exemption(self):
        import re
        empty = _idx([])
        offered = {"purposes": ["house", "farm"], "sizes": ["small", "large"],
                   "roofs": ["gable"], "windows": ["high", "low"], "decor": ["high", "low"]}
        case = {"purpose": "house", "windows": "high", "decor": "low",
                "style": "self-correction", "synonyms": True, "offered": offered}
        self.assertEqual(pd.check(case, "A farm, actually a house, with high windows and low decor",
                                  empty, empty), "")
        plain = dict(case, style="plain")
        system = pd._generate_messages(plain)[0]["content"]
        offered_words = {w.lower() for values in offered.values() for w in values}
        for phrase in re.findall(r'"([^"]+)"', system):
            for token in phrase.lower().split():
                self.assertNotIn(token, offered_words, phrase)
                self.assertNotIn(token, tg.NUMBERS, phrase)
                self.assertFalse(any(c.isdigit() for c in token), phrase)
        self.assertNotIn("windows up high", system)
        self.assertNotIn("room for eight", system)

    def test_capacity_default_and_exclude_generate(self):
        import argparse
        p = argparse.ArgumentParser()
        pd._teacher_parser(p)
        self.assertEqual(p.parse_args(["run"]).capacity, "~/deweyserver/datagen")
        with tempfile.TemporaryDirectory() as run:
            _run("cases", run, "--n", "1", "--seed", "1")
            cases = td.jsonl(os.path.join(run, "cases.jsonl"))
            _stand_in(os.path.join(run, "stand.jsonl"), cases)
            excl = os.path.join(run, "excl.txt")
            with open(excl, "w", encoding="utf-8") as f:
                f.write(_sentence(cases[0]) + "\n")
            rc, out = _run("generate", run, "--stand-in", os.path.join(run, "stand.jsonl"),
                           "--seed-base", "1", "--exclude", excl)
            self.assertEqual(rc, 0)
            self.assertIn("generated: 0", out)
            path = os.path.join(run, "generated.jsonl")
            self.assertTrue(not os.path.exists(path) or os.path.getsize(path) == 0)

    def test_verify_second_run_keeps_rows(self):
        with tempfile.TemporaryDirectory() as run:
            _run("cases", run, "--n", "4", "--seed", "1")
            cases = td.jsonl(os.path.join(run, "cases.jsonl"))
            _stand_in(os.path.join(run, "stand.jsonl"), cases, flip_id=cases[0]["id"])
            argv = ["--stand-in", os.path.join(run, "stand.jsonl"), "--capacity", run,
                    "--max-pc", "3", "--max-server-day", "1", "--max-server-night", "3", "--seed-base", "1"]
            rc, out = _run("generate", run, *argv)
            self.assertEqual(rc, 0)
            rc, out = _run("verify", run, *argv)
            self.assertEqual(rc, 0)
            rc, out = _run("verify", run, *argv)
            self.assertEqual(rc, 0)
            self.assertIn("rejected: 1", out)
            self.assertEqual(len(td.jsonl(os.path.join(run, "kept.jsonl"))), 3)
            self.assertEqual(len(td.jsonl(os.path.join(run, "rejected.jsonl"))), 1)
            self.assertEqual(len(td.jsonl(os.path.join(run, "verified.jsonl"))), 4)

    def test_verify_none_is_retried(self):
        with tempfile.TemporaryDirectory() as run:
            _run("cases", run, "--n", "4", "--seed", "1")
            cases = td.jsonl(os.path.join(run, "cases.jsonl"))
            rows = []
            for case in cases:
                rows.append({"key": f"generate:{case['id']}", "out": {"sentence": _sentence(case)}})
                if case is not cases[0]:
                    rows.append({"key": f"verify:{case['id']}", "out": _label(case)})
            stand = os.path.join(run, "stand.jsonl")
            td.write_jsonl(stand, rows)
            argv = ["--stand-in", stand, "--capacity", run, "--max-pc", "3",
                    "--max-server-day", "1", "--max-server-night", "3", "--seed-base", "1"]
            rc, out = _run("generate", run, *argv)
            self.assertEqual(rc, 0)
            rc, out = _run("verify", run, *argv)
            self.assertEqual(rc, 0)
            verified = td.jsonl(os.path.join(run, "verified.jsonl"))
            self.assertEqual(len(verified), 3)
            self.assertNotIn(cases[0]["id"], {r["id"] for r in verified})
            _stand_in(stand, cases)
            rc, out = _run("verify", run, *argv)
            self.assertEqual(rc, 0)
            self.assertEqual(len(td.jsonl(os.path.join(run, "verified.jsonl"))), 4)
            self.assertIn(cases[0]["id"], {r["id"] for r in td.jsonl(os.path.join(run, "kept.jsonl"))})

    def test_assemble_exclude_and_system_empty(self):
        with tempfile.TemporaryDirectory() as run:
            cases = pd.make_cases(3, 1)
            kept = [{"id": case["id"], "sentence": f"build me a {case['purpose']}",
                     "case": case, "verdict": "kept", "disagreements": {}} for case in cases]
            td.write_jsonl(os.path.join(run, "kept.jsonl"), kept)
            excl = os.path.join(run, "excl.txt")
            with open(excl, "w", encoding="utf-8") as f:
                f.write(kept[0]["sentence"] + "\n")
            rc, out = _run("assemble", run, "--val", "1", "--exclude", excl)
            self.assertEqual(rc, 0)
            train = td.jsonl(os.path.join(run, "train.jsonl"))
            val = td.jsonl(os.path.join(run, "val.jsonl"))
            self.assertEqual(len(train) + len(val), 2)
            self.assertNotIn(kept[0]["id"], {r["id"] for r in train + val})
            by_id = {r["id"]: r for r in kept}
            for row in train + val:
                src = by_id[row["id"]]
                self.assertEqual(row["system"], "")
                self.assertEqual(row["d"], pd.prompt(src["case"]["offered"], src["sentence"]))


def _sentence(case):
    # States exactly the set fields, plus an asked_unoffered word; passes pd.check.
    parts = []
    for f in pd.SET_FIELDS:
        if f in case:
            if case.get("style") == "indirect" and f == "size":
                parts.append("size hint")
            elif case.get("synonyms") and f in ("size", "roof", "windows", "decor"):
                parts.append(f"{f} hint")
            # check() forbids numbers unless storeys or budget is set.
            elif isinstance(case[f], int) and "storeys" not in case and "budget" not in case:
                parts.append(f)
            else:
                parts.append(f"{f} {case[f]}")
    if case.get("style") == "typos" and "purpose" in case:
        parts = [f"purpose {case['purpose'][:-1]}" if p.startswith("purpose ") else p for p in parts]
    if "asked_unoffered" in case:
        parts.append(case["asked_unoffered"])
    tag = ["alpha", "bravo", "charlie", "delta"][int(case["id"][1:]) % 4]
    base = f"I want {tag} " + ", ".join(parts) + " please, " + tag + " indeed."
    if case.get("style") == "self-correction":
        domains = {"purpose": pd.PURPOSES, "size": pd.SIZES,
                   "roof": pd.ROOFS[case.get("culture", "medieval")],
                   "windows": pd.WINDOWS[case.get("culture", "medieval")], "decor": pd.DECOR}
        for f in pd.SET_FIELDS:
            if f in domains and f in case:
                wrong = next(v for v in domains[f] if v != case[f])
                return f"{wrong} actually " + base
    return base


def _label(case):
    return {f: case[f] if f in case else "none" for f in pd.VERIFY_FIELDS}


def _stand_in(path, cases, flip_id=None):
    rows = []
    for case in cases:
        rows.append({"key": f"generate:{case['id']}", "out": {"sentence": _sentence(case)}})
        label = _label(case)
        if case["id"] == flip_id:
            label["purpose"] = "wrong"
        rows.append({"key": f"verify:{case['id']}", "out": label})
    td.write_jsonl(path, rows)


def _run(*argv):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = pd.main(list(argv))
    return rc, buf.getvalue()


class PlanDataExtra(unittest.TestCase):
    def test_generate_verify_stand_in(self):
        with tempfile.TemporaryDirectory() as run:
            _run("cases", run, "--n", "4", "--seed", "1")
            cases = td.jsonl(os.path.join(run, "cases.jsonl"))
            _stand_in(os.path.join(run, "stand.jsonl"), cases, flip_id=cases[0]["id"])
            rc, out = _run("generate", run, "--stand-in", os.path.join(run, "stand.jsonl"),
                           "--capacity", run, "--max-pc", "3", "--max-server-day", "1",
                           "--max-server-night", "3", "--seed-base", "1")
            self.assertEqual(rc, 0)
            self.assertIn("generated: 4", out)
            generated = td.jsonl(os.path.join(run, "generated.jsonl"))
            self.assertEqual(len(generated), 4)
            for row in generated:
                self.assertEqual(pd.check(row["case"], row["sentence"], _idx([]), _idx([])), "")
            rc, out = _run("verify", run, "--stand-in", os.path.join(run, "stand.jsonl"),
                           "--capacity", run, "--max-pc", "3", "--max-server-day", "1",
                           "--max-server-night", "3", "--seed-base", "1")
            self.assertEqual(rc, 0)
            self.assertIn("rejected: 1", out)
            self.assertEqual(len(td.jsonl(os.path.join(run, "kept.jsonl"))), 3)
            rejected = td.jsonl(os.path.join(run, "rejected.jsonl"))
            self.assertEqual(len(rejected), 1)
            self.assertIn("purpose", rejected[0]["disagreements"])
            self.assertEqual(len(td.jsonl(os.path.join(run, "verified.jsonl"))), 4)

    def test_hostile_generate_prompt(self):
        with tempfile.TemporaryDirectory() as run:
            _run("cases", run, "--n", "4", "--seed", "1")
            cases = td.jsonl(os.path.join(run, "cases.jsonl"))
            cases[0]["style"] = "hostile"
            td.write_jsonl(os.path.join(run, "cases.jsonl"), cases)
            _stand_in(os.path.join(run, "stand.jsonl"), cases)
            rc, out = _run("generate", run, "--stand-in", os.path.join(run, "stand.jsonl"),
                           "--seed-base", "1")
            self.assertEqual(rc, 0)
            generated = td.jsonl(os.path.join(run, "generated.jsonl"))
            self.assertEqual(len(generated), 4)
            row = next(r for r in generated if r["id"] == cases[0]["id"])
            self.assertEqual(pd.check(cases[0], row["sentence"], _idx([]), _idx([])), "")


    def test_assemble_row_format(self):
        with tempfile.TemporaryDirectory() as run:
            cases = pd.make_cases(5, 1)
            kept = [{"id": case["id"], "sentence": f"build me a {case['purpose']}",
                     "case": case, "verdict": "kept", "disagreements": {}} for case in cases]
            td.write_jsonl(os.path.join(run, "kept.jsonl"), kept)
            td.write_jsonl(os.path.join(run, "rejected.jsonl"),
                           [{"id": "r00000", "sentence": "build me a house",
                             "case": cases[0], "verdict": "rejected",
                             "disagreements": {"purpose": {"got": "wrong", "want": cases[0]["purpose"]}}}])
            rc, out = _run("assemble", run, "--val", "2")
            self.assertEqual(rc, 0)
            train = td.jsonl(os.path.join(run, "train.jsonl"))
            val = td.jsonl(os.path.join(run, "val.jsonl"))
            self.assertEqual(len(train), 3)
            self.assertEqual(len(val), 2)
            by_id = {r["id"]: r for r in kept}
            for rows, split in ((train, "train"), (val, "val")):
                for row in rows:
                    src = by_id[row["id"]]
                    self.assertEqual(row["d"], pd.prompt(src["case"]["offered"], src["sentence"]))
                    self.assertEqual(row["target"], pd.render(src["case"]))
                    self.assertEqual(row["history"], [])
                    self.assertEqual(row["split"], split)

    def test_sample(self):
        with tempfile.TemporaryDirectory() as run:
            cases = pd.make_cases(5, 1)
            kept = [{"id": case["id"], "sentence": f"build me a {case['purpose']}",
                     "case": case, "verdict": "kept", "disagreements": {}} for case in cases]
            td.write_jsonl(os.path.join(run, "kept.jsonl"), kept)
            td.write_jsonl(os.path.join(run, "rejected.jsonl"),
                           [{"id": "r00000", "sentence": "build me a house",
                             "case": cases[0], "verdict": "rejected",
                             "disagreements": {"purpose": {"got": "wrong", "want": cases[0]["purpose"]}}}])
            rc, out = _run("sample", run, "--n", "2")
            self.assertEqual(rc, 0)
            lines = out.splitlines()
            self.assertEqual(len(lines), 2)
            for line in lines:
                self.assertIn("case", json.loads(line))
            rc, out = _run("sample", run, "--n", "20", "--rejected")
            self.assertEqual(rc, 0)
            lines = out.splitlines()
            self.assertEqual(len(lines), 1)
            self.assertEqual(json.loads(lines[0])["id"], "r00000")


if __name__ == "__main__":
    unittest.main()
