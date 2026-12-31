"""Tests for .claude/hooks/edit_guard.py (#4823). Run: python3 -I -m unittest discover -s tests/hooks -p 'test_*.py'"""
import io
import json
import os
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

HOOK = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '.claude', 'hooks', 'edit_guard.py')


def run(payload, env_extra=None, stdin=None):
    env = {k: v for k, v in os.environ.items() if not k.startswith('RAYLIBGAME_') and k != 'CLAUDE_LOCAL'}
    env.update(env_extra or {})
    data = stdin if stdin is not None else json.dumps(payload)
    return subprocess.run([sys.executable, '-I', HOOK], input=data, capture_output=True, text=True, env=env, timeout=30)


class EditGuardTests(unittest.TestCase):
    def setUp(self):
        self.td = tempfile.TemporaryDirectory()
        self.root = os.path.join(self.td.name, 'RaylibGame-x')
        for d in ('.git', 'src/space', 'docs/notes', 'build'):
            os.makedirs(os.path.join(self.root, d))
        open(os.path.join(self.root, 'docs/notes/code-worker.md'), 'w').close()

    def tearDown(self):
        self.td.cleanup()

    def call(self, rel, key='file_path', **kw):
        return run({'cwd': self.root, 'tool_input': {key: rel}}, **kw)

    def test_src_edit_refused(self):
        p = self.call('src/space/a.cpp')
        self.assertEqual(p.returncode, 2)
        self.assertIn('edit-guard:', p.stderr)

    def test_absolute_path_and_notebook_path_refused(self):
        self.assertEqual(self.call(os.path.join(self.root, 'tools', 'x.sh')).returncode, 2)
        self.assertEqual(self.call('tests/n.ipynb', key='notebook_path').returncode, 2)

    def test_unguarded_paths_allowed(self):
        for rel in ('docs/notes/a.md', '.claude/hooks/x.py', 'README.md', 'src'):
            self.assertEqual(self.call(rel).returncode, 0, rel)

    def test_exception_marker_allows(self):
        with open(os.path.join(self.root, 'build/manual-edit.txt'), 'w') as f:
            f.write('One-Line: typo\nsecond line\n')
        self.assertEqual(self.call('src/space/a.cpp').returncode, 0)

    def test_s0_default_marker_allows(self):
        with open(os.path.join(self.root, 'build/manual-edit.txt'), 'w') as f:
            f.write('s0-default: pipes\n')
        self.assertEqual(self.call('src/space/a.cpp').returncode, 0)

    def test_local_mode_marker_only_while_local_mode_is_on(self):
        home = os.path.join(self.td.name, 'home')
        os.makedirs(os.path.join(home, 'llm'))
        env = {'HOME': home}
        with open(os.path.join(self.root, 'build/manual-edit.txt'), 'w') as f:
            f.write('local-mode: any task\n')
        self.assertEqual(self.call('src/space/a.cpp', env_extra=env).returncode, 2)  # off
        flag = os.path.join(home, 'llm', 'LOCAL_MODE')
        open(flag, 'w').close()
        self.assertEqual(self.call('src/space/a.cpp', env_extra=env).returncode, 0)  # on
        os.remove(os.path.join(self.root, 'build/manual-edit.txt'))
        self.assertEqual(self.call('src/space/a.cpp', env_extra=env).returncode, 2)  # on, but nothing declared

    def test_unknown_marker_refuses(self):
        with open(os.path.join(self.root, 'build/manual-edit.txt'), 'w') as f:
            f.write('because\n')
        self.assertEqual(self.call('src/space/a.cpp').returncode, 2)

    def test_marker_only_first_line_counts(self):
        with open(os.path.join(self.root, 'build/manual-edit.txt'), 'w') as f:
            f.write('because\none-line\n')
        self.assertEqual(self.call('src/space/a.cpp').returncode, 2)

    def test_off_switch(self):
        self.assertEqual(self.call('src/space/a.cpp', env_extra={'RAYLIBGAME_EDIT_GUARD': '0'}).returncode, 0)

    def test_other_repo_not_guarded(self):
        other = os.path.join(self.td.name, 'other')
        os.makedirs(os.path.join(other, '.git'))
        os.makedirs(os.path.join(other, 'src'))
        p = run({'cwd': other, 'tool_input': {'file_path': 'src/a.c'}})
        self.assertEqual(p.returncode, 0)

    def test_no_git_root_allowed(self):
        p = run({'cwd': self.td.name, 'tool_input': {'file_path': os.path.join(self.td.name, 'loose', 'src', 'a.c')}})
        self.assertEqual(p.returncode, 0)

    def test_fail_open_on_bad_input(self):
        self.assertEqual(run(None, stdin='not json').returncode, 0)
        self.assertEqual(run(None, stdin='').returncode, 0)
        self.assertEqual(run(None, stdin='[1]').returncode, 0)
        self.assertEqual(run({'cwd': self.root, 'tool_input': {}}).returncode, 0)

    def test_pure_functions(self):
        sys.path.insert(0, os.path.dirname(HOOK))
        try:
            import edit_guard as g
        finally:
            sys.path.pop(0)
        self.assertEqual(g.get_guard_top('Src\\space\\a.cpp'), 'src')
        self.assertEqual(g.get_guard_top('src'), '')
        self.assertEqual(g.get_guard_top(''), '')
        self.assertTrue(g.test_exception('hook-tests: x'))
        self.assertFalse(g.test_exception(''))

    def test_claude_only_expires(self):
        sys.path.insert(0, os.path.dirname(HOOK))
        try:
            import edit_guard as g
        finally:
            sys.path.pop(0)
        end = 1798131600  # Thu 2026-12-24 11:00 CST
        hook = {'cwd': self.root, 'tool_input': {'file_path': 'src/space/a.cpp'}}

        def decide_at(now):
            with mock.patch.object(g.time, 'time', return_value=now), mock.patch.object(g.sys, 'stderr', io.StringIO()) as err:
                return g.decide(hook, {}), err.getvalue()

        code, msg = decide_at(end - 1)  # no marker
        self.assertEqual(code, 2)
        self.assertIn('claude-only (until Thu 2026-12-24 11:00 CST)', msg)
        with open(os.path.join(self.root, 'build/manual-edit.txt'), 'w') as f:
            f.write('claude-only\n')
        self.assertEqual(decide_at(end - 1)[0], 0)
        self.assertEqual(decide_at(end)[0], 2)
        self.assertEqual(decide_at(end + 1)[0], 2)


if __name__ == '__main__':
    unittest.main()
