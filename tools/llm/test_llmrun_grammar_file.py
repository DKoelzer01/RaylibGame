import os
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
    build_dir = Path(tempfile.mkdtemp(prefix="llmrun-grammar-file-build-"))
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


def _bin(name):
    env = os.environ.get(name)
    if env:
        p = Path(env)
        if not p.is_file():
            raise AssertionError(f"{name}={env} does not exist")
        return p
    bin_dir = _build()
    p = bin_dir / ("llmrun" if name == "LLMRUN" else "rbmconvert")
    if not p.is_file():
        raise AssertionError(f"{p} missing after build")
    return p


def _run(args):
    return subprocess.run(args, capture_output=True, text=True, timeout=120)


class LlmrunGrammarFile(unittest.TestCase):
    def _model(self, td):
        model = Path(td) / "synth.rbm"
        r = _run([str(_bin("RBMCONVERT")), "--synthetic", "--seed", "1", str(model)])
        self.assertEqual(r.returncode, 0, r.stderr)
        return model

    def test_valid_grammar_file_constrains_output(self):
        with tempfile.TemporaryDirectory() as td:
            model = self._model(td)
            grammar = Path(td) / "grammar.txt"
            grammar.write_text('root ::= "he" [a-z]{2,3} "!"\n')
            r = _run([str(_bin("LLMRUN")), "gen", str(model), "hi", "16", "twin",
                      "--grammar-file", str(grammar)])
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn("finished: 1", r.stdout)

    def test_missing_grammar_file_exits_nonzero(self):
        with tempfile.TemporaryDirectory() as td:
            model = self._model(td)
            r = _run([str(_bin("LLMRUN")), "gen", str(model), "hi", "16", "twin",
                      "--grammar-file", str(Path(td) / "nonexistent.txt")])
            self.assertNotEqual(r.returncode, 0)
            self.assertTrue(r.stderr)

    def test_bad_grammar_exits_nonzero(self):
        with tempfile.TemporaryDirectory() as td:
            model = self._model(td)
            grammar = Path(td) / "bad.txt"
            grammar.write_text("root ::= undefined_rule\n")
            r = _run([str(_bin("LLMRUN")), "gen", str(model), "hi", "16", "twin",
                      "--grammar-file", str(grammar)])
            self.assertNotEqual(r.returncode, 0)
            self.assertTrue(r.stderr)

    def test_both_grammar_flags_exits_nonzero(self):
        with tempfile.TemporaryDirectory() as td:
            model = self._model(td)
            grammar = Path(td) / "grammar.txt"
            grammar.write_text('root ::= "he" [a-z]{2,3} "!"\n')
            r = _run([str(_bin("LLMRUN")), "gen", str(model), "hi", "16", "twin",
                      "--grammar", "trade_reply_v1", "--grammar-file", str(grammar)])
            self.assertNotEqual(r.returncode, 0)
            self.assertTrue(r.stderr)


if __name__ == "__main__":
    unittest.main()
