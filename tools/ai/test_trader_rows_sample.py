import json, os, subprocess, sys, tempfile, unittest

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "trader_rows_sample.py")


def row(rid, intent, say=None, act="offer"):
    return {"id": rid, "system": f"sys-{rid}",
            "d": f"decided: {act}/sell/salt/1\ntrader: hi\nthem: «player {rid}»",
            "parsed": {"act": act, "say": say or [f"reply {rid}"]},
            "meta": {"intent": intent, "judge": "secret"}}


def write_jsonl(path, rows):
    with open(path, "w", encoding="utf-8") as f:
        for r in rows:
            f.write(json.dumps(r) + "\n")


def run(run_dir, out, *args):
    return subprocess.run([sys.executable, SCRIPT, run_dir, out, *args],
                          capture_output=True, text=True)


def read_jsonl(path):
    with open(path, encoding="utf-8") as f:
        return [json.loads(l) for l in f if l.strip()]


class SampleTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.run_dir = os.path.join(self.tmp.name, "run")
        os.makedirs(self.run_dir)

    def tearDown(self):
        self.tmp.cleanup()

    def make_rows(self, world=None, cases=None):
        train = [row("w1", "offworld"), row("w2", "insult"), row("o1", "offworld"),
                 row("o2", "offworld"), row("i1", "insult"), row("i2", "insult"),
                 row("c1", "offer"), row("c2", "accept"), row("c3", "counter")]
        val = [row("c4", "refuse")]
        write_jsonl(os.path.join(self.run_dir, "train.jsonl"), train)
        write_jsonl(os.path.join(self.run_dir, "val.jsonl"), val)
        if world is not None:
            write_jsonl(os.path.join(self.run_dir, "world.jsonl"), world)
        if cases is not None:
            write_jsonl(os.path.join(self.run_dir, "cases.jsonl"), cases)
        return train + val

    def test_counts_and_shortfall_printed(self):
        self.make_rows(world=[row("x1", "offworld"), row("x2", "insult")])
        out = os.path.join(self.tmp.name, "out")
        r = run(self.run_dir, out, "--world", "30", "--offworld", "20", "--insult", "20", "--other", "60")
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("world: got 2 of 30 asked", r.stdout)
        self.assertIn("offworld: got 3 of 20 asked", r.stdout)
        self.assertIn("insult: got 3 of 20 asked", r.stdout)
        self.assertIn("other: got 4 of 60 asked", r.stdout)
        sheet, key = read_jsonl(os.path.join(out, "sheet.jsonl")), read_jsonl(out + ".key.jsonl")
        self.assertEqual(len(sheet), 2 + 3 + 3 + 4)
        self.assertEqual(len(key), len(sheet))
        self.assertEqual(len({s["n"] for s in sheet}), len(sheet))
        self.assertEqual(len({k["id"] for k in key}), len(key))

    def test_same_seed_same_sheet(self):
        self.make_rows(world=[row("x1", "offworld")])
        outs = []
        for name in ("a", "b"):
            out = os.path.join(self.tmp.name, name)
            r = run(self.run_dir, out, "--seed", "7")
            self.assertEqual(r.returncode, 0, r.stderr)
            outs.append(open(os.path.join(out, "sheet.jsonl"), "rb").read())
        self.assertEqual(outs[0], outs[1])

    def test_sheet_hides_judge_and_intent(self):
        self.make_rows(world=[row("x1", "offworld")])
        out = os.path.join(self.tmp.name, "out")
        r = run(self.run_dir, out)
        self.assertEqual(r.returncode, 0, r.stderr)
        text = open(os.path.join(out, "sheet.jsonl"), encoding="utf-8").read()
        for bad in ("intent", "judge", "meta"):
            self.assertNotIn(bad, text)
        for line in read_jsonl(os.path.join(out, "sheet.jsonl")):
            self.assertEqual(set(line), {"n", "set", "system_prompt", "customer", "decided", "reply"})

    def test_world_from_world_jsonl(self):
        self.make_rows(world=[row("only-world", "offworld")])
        out = os.path.join(self.tmp.name, "out")
        r = run(self.run_dir, out, "--world", "1")
        self.assertEqual(r.returncode, 0, r.stderr)
        key = {k["id"]: k for k in read_jsonl(out + ".key.jsonl")}
        self.assertTrue(key["only-world"]["world"])
        sheet = read_jsonl(os.path.join(out, "sheet.jsonl"))
        self.assertEqual([s for s in sheet if s["set"] == "world"][0]["customer"], "player only-world")

    def test_world_from_cases_fallback(self):
        cases = [{"id": "c1", "world": True}, {"id": "c2", "world": False}]
        self.make_rows(cases=cases)
        out = os.path.join(self.tmp.name, "out")
        r = run(self.run_dir, out, "--world", "5", "--other", "0")
        self.assertEqual(r.returncode, 0, r.stderr)
        key = {k["id"]: k for k in read_jsonl(out + ".key.jsonl")}
        self.assertTrue(key["c1"]["world"])
        self.assertNotIn("c2", key)

    def test_decided_full_value(self):
        self.make_rows(world=[row("x1", "offworld", act="counter")])
        out = os.path.join(self.tmp.name, "out")
        r = run(self.run_dir, out)
        self.assertEqual(r.returncode, 0, r.stderr)
        sheet = read_jsonl(os.path.join(out, "sheet.jsonl"))
        entry = [s for s in sheet if s["customer"] == "player x1"][0]
        self.assertEqual(entry["decided"], "counter/sell/salt/1")

    def test_empty_existing_out_ok(self):
        self.make_rows(world=[row("x1", "offworld")])
        out = os.path.join(self.tmp.name, "out")
        os.makedirs(out)
        r = run(self.run_dir, out)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertTrue(os.path.exists(os.path.join(out, "sheet.jsonl")))

    def test_refuses_existing_sheet(self):
        self.make_rows(world=[row("x1", "offworld")])
        out = os.path.join(self.tmp.name, "out")
        self.assertEqual(run(self.run_dir, out).returncode, 0)
        before = open(os.path.join(out, "sheet.jsonl"), "rb").read()
        r = run(self.run_dir, out)
        self.assertNotEqual(r.returncode, 0)
        self.assertEqual(before, open(os.path.join(out, "sheet.jsonl"), "rb").read())


if __name__ == "__main__":
    unittest.main()
