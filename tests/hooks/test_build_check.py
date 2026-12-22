"""Tests for .claude/hooks/build_check.py (#4823). Run: python3 -I -m unittest discover -s tests/hooks -p 'test_*.py'

A stand-in `cmake` on PATH plays the build, so no test compiles anything."""
import json
import os
import subprocess
import sys
import tempfile
import time
import unittest

HOOKS = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '.claude', 'hooks')
HOOK = os.path.join(HOOKS, 'build_check.py')
sys.path.insert(0, HOOKS)
import build_check as b  # noqa: E402

FAKE_CMAKE = '''#!/bin/sh
echo "$@" >> "$FAKE_CALLS"
printf '%b' "$FAKE_OUT"
if [ -n "$FAKE_LATE" ]; then (sleep 2; : > "$FAKE_LATE") & fi
sleep "${FAKE_SLEEP:-0}"
exit "${FAKE_RC:-0}"
'''


class BuildCheck(unittest.TestCase):
    def setUp(self):
        self.td = tempfile.TemporaryDirectory()
        self.repo = os.path.join(self.td.name, 'repo')
        self.calls = os.path.join(self.td.name, 'calls')
        self._file('repo/CMakeLists.txt')
        self._file('repo/.git')  # a worktree's .git is a file
        self._file('repo/build/check/CMakeCache.txt')
        self.src = self._file('repo/src/x.cpp')
        os.chmod(self._file('bin/cmake', FAKE_CMAKE), 0o755)
        self.env = {'PATH': os.path.join(self.td.name, 'bin') + os.pathsep + os.environ['PATH'],
                    'TEMP': self.td.name, 'FAKE_CALLS': self.calls, 'FAKE_OUT': ''}

    def tearDown(self):
        self.td.cleanup()

    def _file(self, name, text=''):
        p = os.path.join(self.td.name, name)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p, 'w') as fh:
            fh.write(text)
        return p

    def decide(self, path=None, deadline=b.DEADLINE, lock_wait=b.LOCK_WAIT, **fake):
        hook = {'tool_name': 'Edit', 'tool_input': {'file_path': path or self.src}, 'cwd': self.repo}
        return b.decide(hook, dict(self.env, **fake), deadline, lock_wait)

    def built(self):
        return os.path.exists(self.calls)

    def test_skips(self):
        for path in (self._file('repo/notes.md'), self._file('loose/y.cpp')):
            self.assertEqual(self.decide(path, FAKE_RC='1'), (0, '', ''), path)
        os.remove(os.path.join(self.repo, 'build', 'check', 'CMakeCache.txt'))
        self.assertEqual(self.decide(FAKE_RC='1'), (0, '', ''))
        self.assertFalse(self.built())

    def test_quiet_window(self):
        self._file('repo/tools/slot.sh', 'exit 0\n')
        self.assertEqual(self.decide(FAKE_RC='1'), (0, '', ''))
        self.assertFalse(self.built())
        self._file('repo/tools/slot.sh', 'exit 1\n')
        self.assertEqual(self.decide(), (0, '', ''))
        self.assertTrue(self.built())

    def test_ok_build_is_silent_and_relative_path_uses_cwd(self):
        self.assertEqual(self.decide('src/x.cpp', FAKE_OUT='other.cpp:1: warning: w\\n'), (0, '', ''))
        with open(self.calls) as fh:
            self.assertEqual(fh.read(), '--build %s -j 4\n' % os.path.join(self.repo, 'build', 'check'))

    def test_warnings_in_the_edited_file(self):
        code, out, err = self.decide(FAKE_OUT='src/x.cpp:3: warning: unused\\n' * 12 + 'src/z.cpp:1: warning: w\\n')
        self.assertEqual((code, out), (2, ''))
        self.assertIn('warnings in x.cpp', err)
        self.assertEqual(err.count('unused'), 10)
        self.assertNotIn('z.cpp', err)

    def test_errors(self):
        code, out, err = self.decide(FAKE_RC='2', FAKE_OUT='note\\nsrc/z.cpp:1: error: boom\\n' * 30)
        self.assertEqual((code, out), (2, ''))
        self.assertIn('build/check failed after editing x.cpp', err)
        self.assertEqual(err.count('boom'), 25)
        self.assertNotIn('note', err)

    def test_nonzero_without_compiler_error_does_not_block(self):
        code, out, err = self.decide(FAKE_RC='137', FAKE_OUT=''.join('line%d\\n' % i for i in range(20)))
        self.assertEqual((code, err), (0, ''))
        self.assertIn('cmake exited 137', out)
        self.assertIn('line12', out)
        self.assertNotIn('line11\n', out)

    def test_deadline(self):
        start = time.monotonic()
        late = os.path.join(self.td.name, 'late')
        code, out, err = self.decide(deadline=1, FAKE_SLEEP='20', FAKE_LATE=late)
        self.assertLess(time.monotonic() - start, 10)
        self.assertEqual((code, err), (0, ''))
        self.assertIn('this is not a failure', out)
        time.sleep(3)  # the fake cmake's background child would have written the marker at ~2 s
        self.assertFalse(os.path.exists(late), 'build child outlived the deadline')

    def test_lock_held(self):
        with b._lock(self.repo, self.env, 0):
            self.assertEqual(self.decide(lock_wait=0.3, FAKE_RC='1'), (0, '', ''))
        self.assertFalse(self.built())

    def test_hook_process(self):
        env = dict(os.environ, **self.env)
        env.update(FAKE_RC='2', FAKE_OUT='src/x.cpp:1: error: boom\\n')

        def run(data):
            return subprocess.run([sys.executable, '-I', HOOK], input=data, capture_output=True, text=True, env=env,
                                  timeout=30)

        p = run(json.dumps({'tool_input': {'file_path': self.src}}))
        self.assertEqual(p.returncode, 2)
        self.assertIn('boom', p.stderr)
        p = run('garbage')
        self.assertEqual((p.returncode, p.stdout, p.stderr), (0, '', ''))


if __name__ == '__main__':
    unittest.main()
