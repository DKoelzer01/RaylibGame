import hashlib
import subprocess
import tempfile
import unittest
from pathlib import Path

_CACHE = {}


def _repo_root():
    return Path(__file__).resolve().parents[2]


def _build():
    if "bin_dir" in _CACHE:
        return _CACHE["bin_dir"]
    root = _repo_root()
    build_dir = Path(tempfile.mkdtemp(prefix="llmrun-eval-record-build-"))
    bin_dir = build_dir / "bin"
    cfg = subprocess.run(
        ["cmake", "-S", str(root), "-B", str(build_dir), "-G", "Unix Makefiles",
         "-DCMAKE_BUILD_TYPE=Release", "-DRAYLIBGAME_HEADLESS=ON",
         "-DRAYLIBGAME_LLM_TOOLS=ON", f"-DGAME_OUTPUT_DIR={bin_dir}"],
        capture_output=True, text=True)
    if cfg.returncode != 0:
        raise AssertionError(f"cmake configure failed:\n{cfg.stdout}\n{cfg.stderr}")
    bld = subprocess.run(
        ["cmake", "--build", str(build_dir), "-j", "4",
         "--target", "llmrun", "rbmconvert"],
        capture_output=True, text=True)
    if bld.returncode != 0:
        raise AssertionError(f"cmake build failed:\n{bld.stdout}\n{bld.stderr}")
    _CACHE["bin_dir"] = bin_dir
    return bin_dir


def _run(args, cwd):
    return subprocess.run(args, capture_output=True, text=True, cwd=str(cwd))


CASE = ('{"id":"s001","cat":"buy","player":"I want eggs",'
        '"ctx":{"items":[{"id":"egg","side":"sell","qty":4,"lo":10,"hi":20}]},'
        '"expect":{"act_in":["offer"]}}\n')


def _make_model(bin_dir, td):
    model = td / "synth.rbm"
    r = _run([str(bin_dir / "rbmconvert"), "--synthetic", "--seed", "1", str(model)], td)
    assert r.returncode == 0, r.stderr
    return model


class LlmrunEvalRecord(unittest.TestCase):
    def test_record_prints_eval_line(self):
        bin_dir = _build()
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            model = _make_model(bin_dir, td)
            cases = td / "cases.jsonl"
            cases.write_text(CASE)
            out = td / "out"
            r = _run([str(bin_dir / "llmrun"), "eval", str(model), "--cases", str(cases),
                      "--out", str(out), "--limit", "1", "--record", "models/base.rbm"], _repo_root())
            self.assertEqual(r.returncode, 0, r.stderr)
            lines = r.stdout.splitlines()
            self.assertGreaterEqual(len(lines), 2)
            prefix = f"# eval models/base.rbm cases.jsonl {hashlib.sha256(CASE.encode()).hexdigest()} "
            self.assertTrue(lines[1].startswith(prefix), lines[1])
            parts = lines[1][len(prefix):].split()
            self.assertEqual(len(parts), 6)
            for v in parts[:5]:
                float(v)
            self.assertEqual(parts[5], "1")

    def test_record_refuses_space_in_entry_path(self):
        bin_dir = _build()
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            model = _make_model(bin_dir, td)
            cases = td / "cases.jsonl"
            cases.write_text(CASE)
            out = td / "out"
            r = _run([str(bin_dir / "llmrun"), "eval", str(model), "--cases", str(cases),
                      "--out", str(out), "--limit", "1", "--record", "models/bad path.rbm"], _repo_root())
            self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
            self.assertIn("space", r.stderr)
            self.assertFalse((out / "eval_results.jsonl").exists())

    def test_record_refuses_space_in_cases_file(self):
        bin_dir = _build()
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            model = _make_model(bin_dir, td)
            cases = td / "my cases.jsonl"
            cases.write_text(CASE)
            out = td / "out"
            r = _run([str(bin_dir / "llmrun"), "eval", str(model), "--cases", str(cases),
                      "--out", str(out), "--limit", "1", "--record", "models/base.rbm"], _repo_root())
            self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
            self.assertFalse((out / "eval_results.jsonl").exists())

    def test_record_refuses_overlong_entry_path(self):
        bin_dir = _build()
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            model = _make_model(bin_dir, td)
            cases = td / "cases.jsonl"
            cases.write_text(CASE)
            out = td / "out"
            r = _run([str(bin_dir / "llmrun"), "eval", str(model), "--cases", str(cases),
                      "--out", str(out), "--limit", "1", "--record", "m" * 450 + ".rbm"], _repo_root())
            self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
            self.assertFalse((out / "eval_results.jsonl").exists())

    def test_record_refuses_parent_entry_path(self):
        bin_dir = _build()
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            model = _make_model(bin_dir, td)
            cases = td / "cases.jsonl"
            cases.write_text(CASE)
            out = td / "out"
            r = _run([str(bin_dir / "llmrun"), "eval", str(model), "--cases", str(cases),
                      "--out", str(out), "--limit", "1", "--record", "../x.rbm"], _repo_root())
            self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
            self.assertFalse((out / "eval_results.jsonl").exists())

    def test_no_record_prints_no_eval_line(self):
        bin_dir = _build()
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            model = _make_model(bin_dir, td)
            cases = td / "cases.jsonl"
            cases.write_text(CASE)
            out = td / "out"
            r = _run([str(bin_dir / "llmrun"), "eval", str(model), "--cases", str(cases),
                      "--out", str(out), "--limit", "1"], _repo_root())
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertNotIn("# eval", r.stdout)


if __name__ == "__main__":
    unittest.main()
