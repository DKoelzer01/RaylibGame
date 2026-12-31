import os
import re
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
    build_dir = Path(tempfile.mkdtemp(prefix="llmrun-special-build-"))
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
    return subprocess.run(args, capture_output=True, text=True)


def _prompt_tokens(stdout):
    m = re.search(r"^prompt_tokens: (\d+)$", stdout, re.MULTILINE)
    if not m:
        raise AssertionError(f"no prompt_tokens line in stdout:\n{stdout}")
    return int(m.group(1))


class LlmrunSpecial(unittest.TestCase):
    def test_special_changes_prompt_token_count(self):
        llmrun = _bin("LLMRUN")
        rbmconvert = _bin("RBMCONVERT")
        with tempfile.TemporaryDirectory() as td:
            model = Path(td) / "synth.rbm"
            r = _run([str(rbmconvert), "--synthetic", "--seed", "1", str(model)])
            self.assertEqual(r.returncode, 0, r.stderr)
            prompt = "<|im_start|>hi<|im_end|>"
            default = _run([str(llmrun), "gen", str(model), prompt, "1", "twin"])
            self.assertEqual(default.returncode, 0, default.stderr)
            special = _run([str(llmrun), "gen", str(model), prompt, "1", "twin", "--special"])
            self.assertEqual(special.returncode, 0, special.stderr)
            self.assertLess(_prompt_tokens(special.stdout), _prompt_tokens(default.stdout))


if __name__ == "__main__":
    unittest.main()
