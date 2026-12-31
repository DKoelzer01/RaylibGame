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
    build_dir = Path(tempfile.mkdtemp(prefix="llmrun-eval-outdir-build-"))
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


class LlmrunEvalOutdir(unittest.TestCase):
    def test_eval_creates_missing_out_dir(self):
        bin_dir = _build()
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            model = td / "synth.rbm"
            r = _run([str(bin_dir / "rbmconvert"), "--synthetic", "--seed", "1", str(model)], td)
            self.assertEqual(r.returncode, 0, r.stderr)
            cases = td / "cases.jsonl"
            cases.write_text(CASE)
            out = td / "nested" / "deep"
            r = _run([str(bin_dir / "llmrun"), "eval", str(model), "--cases", str(cases),
                      "--out", str(out), "--limit", "1"], _repo_root())
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertTrue((out / "eval_results.jsonl").is_file())
            self.assertTrue((out / "eval_results.jsonl").read_text().strip())

    def test_eval_rejects_out_naming_a_file(self):
        bin_dir = _build()
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            model = td / "synth.rbm"
            r = _run([str(bin_dir / "rbmconvert"), "--synthetic", "--seed", "1", str(model)], td)
            self.assertEqual(r.returncode, 0, r.stderr)
            cases = td / "cases.jsonl"
            cases.write_text(CASE)
            blocker = td / "blocker"
            blocker.write_text("x")
            r = _run([str(bin_dir / "llmrun"), "eval", str(model), "--cases", str(cases),
                      "--out", str(blocker), "--limit", "1"], _repo_root())
            self.assertEqual(r.returncode, 1, r.stdout + r.stderr)
            self.assertIn("cannot create output directory", r.stderr)
            self.assertIn(str(blocker), r.stderr)


if __name__ == "__main__":
    unittest.main()
