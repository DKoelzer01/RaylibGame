"""The release check must run only Llm.* (see tools/ci/release_build_check.sh).
Run: python3 -I -m unittest discover -s tests/ci -p 'test_release_build_check.py'"""
import os
import unittest

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..',
                      'tools', 'ci', 'release_build_check.sh')


class ReleaseBuildCheckTest(unittest.TestCase):
    def test_release_check_runs_only_llm_suite(self):
        with open(SCRIPT) as fh:
            text = fh.read()
        self.assertIn("--gtest_filter='Llm.*'", text)
        self.assertIn('RAYLIBGAME_LLM_ALLOW_NO_MANIFEST=1', text)
        self.assertIn('-DRAYLIBGAME_RELEASE_BUILD=ON', text)


if __name__ == '__main__':
    unittest.main()
