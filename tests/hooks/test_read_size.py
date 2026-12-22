"""Tests for .claude/hooks/read_size.py (#4823). Run: python3 -I -m unittest discover -s tests/hooks -p 'test_*.py'"""
import json
import os
import subprocess
import sys
import tempfile
import unittest

HOOKS = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '.claude', 'hooks')
HOOK = os.path.join(HOOKS, 'read_size.py')
sys.path.insert(0, HOOKS)
import read_size as r  # noqa: E402


class ReadSize(unittest.TestCase):
    def setUp(self):
        self.td = tempfile.TemporaryDirectory()
        self.small = self._file('small.txt', 100)
        self.edge = self._file('edge.txt', 600)
        self.big = self._file('big.txt', 1500)
        self.img = self._file('x.png', 1500)

    def tearDown(self):
        self.td.cleanup()

    def _file(self, name, lines):
        p = os.path.join(self.td.name, name)
        with open(p, 'w') as f:
            f.write('x\n' * lines)
        return p

    def test_overflow(self):
        cases = [
            (None, {'file_path': self.small}), (None, {'file_path': self.edge}), (1500, {'file_path': self.big}),
            (None, {'file_path': self.big, 'limit': 200}), (None, {'file_path': self.big, 'offset': 1000}),
            (None, {'file_path': self.big, 'offset': 1, 'limit': 200}),
            (1500, {'file_path': self.big, 'offset': 100}), (None, {'file_path': self.img}),
            (None, {'file_path': os.path.join(self.td.name, 'missing.txt')}),
            (None, {'file_path': '\\\\DEWEYSERVER\\files\\big.txt'}), (None, {}),
        ]
        for want, arg in cases:
            self.assertEqual(r.get_read_overflow(arg), want, arg)

    def run_hook(self, data, **extra):
        env = {k: v for k, v in os.environ.items() if not k.startswith('RAYLIBGAME_')}
        env.update(extra)
        p = subprocess.run([sys.executable, '-I', HOOK], input=data, capture_output=True, text=True, env=env, timeout=30)
        self.assertEqual(p.returncode, 0)
        return p.stdout

    def test_hook_json(self):
        big = json.dumps({'hook_event_name': 'PreToolUse', 'tool_name': 'Read', 'tool_input': {'file_path': self.big}})
        out = json.loads(self.run_hook(big))['hookSpecificOutput']
        self.assertEqual(out['permissionDecision'], 'deny')
        self.assertIn('1500 lines', out['permissionDecisionReason'])
        self.assertEqual(self.run_hook(big, RAYLIBGAME_READ_SIZE='0'), '')
        self.assertEqual(self.run_hook(json.dumps({'tool_name': 'Read', 'tool_input': {'file_path': self.small}})), '')
        self.assertEqual(self.run_hook('garbage'), '')


if __name__ == '__main__':
    unittest.main()
